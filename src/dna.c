#include "tevox.h"

#include <strings.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* DNA brackets describe evidence for a specific annotated pair. They
 * never manufacture MCScanX contexts, WGD metadata or biological calls. */
#define DNA_RADIUS 50000

typedef struct {
    uint64_t group[2];
} Bracket;

struct TvDnaIndex {
    Bracket *alignment;
    Bracket *edge;
    int *partner;
    bool *slot;
};

static void *zeroes(size_t count, size_t width)
{
    return memset(tv_grow(NULL, count, width), 0, count * width);
}

void tv_free_dna(TvRun *run)
{
    if (!run->dna) return;
    free(run->dna->alignment);
    free(run->dna->edge);
    free(run->dna->partner);
    free(run->dna->slot);
    free(run->dna);
    run->dna = NULL;
}

int tv_load_chromosomes(TvRun *run, const char *path)
{
    if (tv_register_input(run, "chromosome_map", path) != 0) return -1;
    FILE *fp = fopen(path, "r");
    char *line = NULL;
    size_t size = 0, count = 0;
    if (!fp) {
        tv_print_error("cannot open chromosome map '%s'", path);
        return -1;
    }
    while (getline(&line, &size, fp) >= 0) {
        char *fields[4];
        char *row = tv_strip(line);
        if (!*row || *row == '#') continue;
        count++;
        if (count == 1) {
            if (strcmp(row, "genome_id\tcontig\tchromosome_id") != 0) goto bad;
            continue;
        }
        if (tv_split_tabs(row, fields, 4) != 3 || !*fields[2]
            || strpbrk(fields[2], " \r\n")) goto bad;
        int g = tv_genome_id(run, fields[0]);
        TvContig *c = g < 0 ? NULL : tv_find_contig(&run->genomes[g], fields[1]);
        if (!c || c->chromosome_id) goto bad;
        c->chromosome_id = tv_dupstr(fields[2]);
    }
    if (ferror(fp) || count < 2) goto bad;
    free(line);
    return fclose(fp) == 0 ? 0 : -1;
bad:
    tv_print_error("%s: invalid chromosome map at record %zu (check header, contig and duplicates)",
                   path, count);
    fclose(fp);
    free(line);
    return -1;
}

static const char *chromosome(const TvRun *run, int node)
{
    const TvTE *te = &run->nodes[node];
    const char *id = run->genomes[te->genome].contigs[te->contig_index].chromosome_id;
    if (!id || !strcmp(id, ".") || !strcasecmp(id, "unknown")
        || !strcasecmp(id, "unplaced") || !strcasecmp(id, "unlocalized")
        || !strcasecmp(id, "NA")) return NULL;
    return id;
}

static bool anchor_quality(const TvRun *run, const TvPaf *p)
{
    /* Targeted windows are not independent neighbourhood evidence. */
    if (p->query_te_id || p->provider != TV_ALIGNMENT_PAF || !p->mapq_observed
        || p->mapq < run->cfg.min_mapq || p->mapq < 20
        || !(p->aggregate_identity >= 0.90) || p->matches < 100
        || p->matches > p->qend - p->qstart || p->matches > p->tend - p->tstart) {
        return false;
    }
    bool eqx = p->identity_method == TV_IDENTITY_EQX;
    size_t count = eqx ? p->n_ops : p->n_identity_ops;
    if (count) {
        const TvCigarOp *ops = eqx ? p->ops : p->identity_ops;
        int64_t matches = 0;
        double length = 0.0;
        for (size_t i = 0; i < count; i++) {
            TvCigarOp op = ops[i];
            if (op.code == '=') matches += op.length;
            length += (double)op.length;
        }
        if (matches < 100 || (double)matches < 0.9 * length) return false;
    }
    return true;
}

/* Independent neighbours must bracket the entire central record on
 * both axes. Never carve extra votes from its own CIGAR or reverse view. */
static Bracket find_bracket(TvRun *run, const TvPaf *p)
{
    Bracket result = {{0, 0}};
    if (p->provider != TV_ALIGNMENT_PAF || !p->mapq_observed
        || p->mapq < run->cfg.min_mapq || p->mapq < 20) return result;
    int64_t lo = p->qstart < DNA_RADIUS ? 0 : p->qstart - DNA_RADIUS;
    int64_t hi = p->qlen - p->qend < DNA_RADIUS ? p->qlen : p->qend + DNA_RADIUS;
    TvIndexRange range = tv_paf_index_range(run, p->query_genome, p->target_genome,
                                            p->qcontig_index, lo, hi);
    int64_t best[2] = {INT64_MAX, INT64_MAX};
    for (size_t i = range.begin; i < range.end; i++) {
        const TvPaf *a = &run->pafs[run->paf_interval_index[i].value];
        run->performance.paf_records_examined++;
        if (a->origin != p->origin || a->evidence_group_id == p->evidence_group_id
            || a->strand != p->strand || a->tcontig_index != p->tcontig_index
            || !anchor_quality(run, a)) continue;
        int side = a->qend <= p->qstart ? 0 : 1;
        int64_t dq = side == 0 ? p->qstart - a->qend : a->qstart - p->qend;
        bool target_left = (side == 0) == (p->strand == '+');
        int64_t dt = target_left ? p->tstart - a->tend : a->tstart - p->tend;
        if (dq < 0 || dq > DNA_RADIUS || dt < 0 || dt > DNA_RADIUS
            || dq > 2 * dt + 1000 || dt > 2 * dq + 1000) continue;
        int64_t distance = dq + dt;
        if (distance < best[side]) {
            result.group[side] = a->evidence_group_id;
            best[side] = distance;
        } else if (distance == best[side] && result.group[side] != a->evidence_group_id) {
            result.group[side] = 0; /* tied placement */
        }
    }
    return result;
}

void tv_find_dna_brackets(TvRun *run)
{
    struct TvDnaIndex *d = run->dna = zeroes(1, sizeof(*d));
    d->alignment = zeroes(run->n_pafs, sizeof(*d->alignment));
    bool *seen = zeroes(run->n_pafs, sizeof(*seen));
    for (size_t i = 0; i < run->n_projections; i++) {
        const TvProjection *p = &run->projections[i];
        int k = p->paf_index;
        if (!seen[k] && p->near_best && p->selected_candidate_index >= 0) {
            d->alignment[k] = find_bracket(run, &run->pafs[k]);
            seen[k] = true;
        }
    }
    free(seen);
}

bool tv_dna_supported(const TvRun *run, const TvCandidate *c)
{
    if (!run->dna || !c->eligible || !c->selected || !c->graph_retained
        || c->family_relation != TV_FAMILY_MATCH) return false;
    const TvProjection *p = &run->projections[c->projection_index];
    const uint64_t *g = run->dna->alignment[p->paf_index].group;
    return p->near_best && p->technical_state == TV_TECH_CALLABLE
        && p->copy_body_supported && p->te_aligned_fraction >= 0.8 && p->identity >= 0.9
        && g[0] && g[1] && g[0] != g[1];
}

typedef struct {
    int hub, genome, node;
    const char *chr;
} Copy;

static int compare_copy(const void *left, const void *right)
{
    const Copy *a = left, *b = right;
    if (a->hub != b->hub) return a->hub < b->hub ? -1 : 1;
    if (a->genome != b->genome) return a->genome < b->genome ? -1 : 1;
    return strcmp(a->chr, b->chr);
}

/* Only a star of unambiguous homologues of the SAME reference TE
 * qualifies. No transitive copy assignment via an unrelated bridge. */
void tv_assign_dna_slots(TvRun *run)
{
    struct TvDnaIndex *d = run->dna;
    d->edge = zeroes(run->n_edges, sizeof(*d->edge));
    unsigned char *directions = zeroes(run->n_edges, sizeof(*directions));
    d->partner = tv_grow(NULL, run->n_nodes, sizeof(*d->partner));
    d->slot = zeroes(run->n_nodes, sizeof(*d->slot));
    for (size_t i = 0; i < run->n_nodes; i++) d->partner[i] = -1;
    for (size_t i = 0; i < run->n_projections; i++) {
        const TvProjection *p = &run->projections[i];
        if (p->selected_candidate_index < 0) continue;
        const TvCandidate *c = &run->candidates[p->selected_candidate_index];
        if (!tv_dna_supported(run, c)) continue;
        int a = p->source_te, b = c->target_te;
        if (a > b) { int tmp = a; a = b; b = tmp; }
        size_t lo = 0, hi = run->n_edges;
        while (lo < hi) {
            size_t mid = lo + (hi - lo) / 2;
            const TvEdge *e = &run->edges[mid];
            if (e->a < a || (e->a == a && e->b < b)) lo = mid + 1;
            else hi = mid;
        }
        if (lo == run->n_edges || run->edges[lo].a != a || run->edges[lo].b != b) continue;
        const TvPaf *paf = &run->pafs[p->paf_index];
        directions[lo] |= (unsigned char)(paf->strand == '+' ? 1u : 2u);
        Bracket bracket = d->alignment[p->paf_index];
        if (p->source_te != a && paf->strand == '-') {
            uint64_t tmp = bracket.group[0];
            bracket.group[0] = bracket.group[1];
            bracket.group[1] = tmp;
        }
        if (!d->edge[lo].group[0] || bracket.group[0] < d->edge[lo].group[0]
            || (bracket.group[0] == d->edge[lo].group[0]
                && bracket.group[1] < d->edge[lo].group[1])) d->edge[lo] = bracket;
    }
    for (size_t i = 0; i < run->n_edges; i++) {
        const TvEdge *e = &run->edges[i];
        if (directions[i] == 3u) d->edge[i] = (Bracket){{0, 0}};
        if (!d->edge[i].group[0] || e->score < run->cfg.min_edge_score
            || e->membership_logit <= 0.0
            || e->membership_score < run->cfg.min_membership_score) continue;
        d->partner[e->a] = d->partner[e->a] == -1 ? e->b : -2;
        d->partner[e->b] = d->partner[e->b] == -1 ? e->a : -2;
    }
    free(directions);
    Copy *copies = tv_grow(NULL, run->n_nodes, sizeof(*copies));
    size_t n = 0;
    for (size_t i = 0; i < run->n_nodes; i++) {
        if (d->partner[i] < 0) continue;
        const char *id = chromosome(run, (int)i);
        if (id) copies[n++] = (Copy){d->partner[i], run->nodes[i].genome, (int)i, id};
    }
    qsort(copies, n, sizeof(*copies), compare_copy);
    for (size_t i = 0; i < n;) {
        size_t j = i + 1;
        bool unique = true;
        while (j < n && copies[j].hub == copies[i].hub
               && copies[j].genome == copies[i].genome) {
            if (strcmp(copies[j].chr, copies[j - 1].chr) == 0) unique = false;
            j++;
        }
        if (unique && j - i >= 2) {
            for (size_t k = i; k < j; k++) d->slot[copies[k].node] = true;
        }
        i = j;
    }
    free(copies);
}

bool tv_dna_copy_slot(const TvRun *run, int node)
{
    return run->dna && run->dna->slot[node];
}

int tv_dna_partner(const TvRun *run, int node)
{
    return tv_dna_copy_slot(run, node) ? run->dna->partner[node] : -1;
}

bool tv_dna_merge_allowed(const TvRun *run, int a, int b)
{
    bool left = tv_dna_copy_slot(run, a), right = tv_dna_copy_slot(run, b);
    if (!left && !right) return true;
    return left && right && run->dna->partner[a] == run->dna->partner[b]
        && strcmp(chromosome(run, a), chromosome(run, b)) != 0;
}

const uint64_t *tv_dna_anchors(const TvRun *run, const TvEdge *edge)
{
    if (!run->dna) return NULL;
    const uint64_t *groups = run->dna->edge[edge - run->edges].group;
    return groups[0] ? groups : NULL;
}
