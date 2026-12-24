# Exact assembly component audit

Apply a conservative, opt-in operation to explicitly designated chromosome
records in an assembly. Keep all primary records. A secondary record must
be at least 10 kb, at least 95% ACGT, and start and end with a called base.
Require a full-length literal match, including internal N and IUPAC
positions, in exactly one orientation and location among all primaries.
Both interval boundaries must be chromosome ends or immediately adjacent
to a run of at least 100 Ns. Require at least one gap boundary. Reject
overlap between component claims. Coordinates are zero-based and half-open.

The default thresholds are set after inspecting assembly formatting and
the earlier 64 matches on elegans, before running the new tool. The
comparison on this assembly is a regression check, not a blind test.
Recheck against alpha.14 with both strands, and compare assembly digests.
Construct synthetic controls containing exact components in both directions,
non-boundary exact copies, repeated whole components, overlapping claims,
changed, truncated, ambiguous and short copies. Record all outcomes.
Reassignment of masks or annotation coordinates requires an explicit map.

Before the final real and simulated evaluations, add a low-complexity
guard for nearly periodic components. Require 64 different ACGT hexamers,
sampling every max(1, length // 8192) positions. Also audit kikkawai,
takahashii, biarmipes, teissieri and santomea. Limit the partial suzukii
comparison to the explicitly assembled CM record of chromosome 4.
