# GIAB 与小鼠 PCR 的 52 个真实窗口复测

本次在原始目标组装上重新比对每个源 TE 及两侧各 50 kb，比较 alpha.2 与 alpha.3 的 `--inference v2`。两个版本在同一比对配置下的 52 个判定均一致。未能判定的位点保留在分母中。

| 比对设置及报告 | 两版各自的 GIAB 空位点召回 | 两版各自的小鼠 PCR 状态正确数 |
| --- | --- | --- |
| [历史参数 asm10](accuracy_v2/windows_asm10.json) | 41/42 | 10/10，8 空、2 存在 |
| [敏感性检查 asm5，窗口参数 40](accuracy_v2/windows_asm5.json) | 41/42 | 8/10，6 空、2 存在、2 未判定 |

人类同一个位点的侧翼支持不足。小鼠在第二种配置下有两处缺少跨越 TE 的比对。这说明上游比对会影响可判定率，本次复测未显示真实样本准确率提高。

## 复现

从新版源码根目录运行以下命令。实测使用 Python 3.12、pyBigWig 0.3.30 和 minimap2 2.30-r1287。六份原始下载共约 4 GB，单次建索引的峰值内存约 12 GB。需要 Git、C 编译器、make 和 zlib 开发包。

```sh
set -eu
make
mkdir -p build/window-data
git clone --no-checkout https://github.com/Wzhennan-icmm/TEvoX.git build/window-alpha2
git -C build/window-alpha2 checkout --detach a1764135985e191d2dbc94ccba262d2ce5112a83
make -C build/window-alpha2
git clone --depth 1 --branch v2.30 https://github.com/lh3/minimap2.git build/window-minimap2
make -C build/window-minimap2
python3.12 -m venv build/window-env
build/window-env/bin/python -m pip install numpy==2.3.5 pyBigWig==0.3.30
```

下列步骤从[冻结清单](results/sources/)提取各文件的 `original_url`，按脚本约定命名并校验大小和 SHA-256。保留原始格式，`cast.repeats` 为 gzip 压缩的 RepeatMasker 表，`hg002_mat.repeats` 为 bigBed。

```sh
build/window-env/bin/python - <<'PY'
import json, pathlib, shutil, sys, urllib.request
sys.path.insert(0, 'studies/validation')
from window_replay import FILES, RESULTS, frozen, original
data = pathlib.Path('build/window-data')
for name, prefix in FILES.items():
    manifest, = (RESULTS / 'sources').glob(prefix + '*.provenance.json')
    url = json.loads(frozen('sources/' + manifest.name).read_text())['original_url']
    print(name, url, flush=True)
    if not (data / name).exists():
        with urllib.request.urlopen(url) as source, (data / name).open('xb') as out:
            shutil.copyfileobj(source, out)
    original(data, name)
PY
build/window-env/bin/python studies/validation/window_replay.py \
  --data build/window-data --output build/window-results \
  --minimap2 build/window-minimap2/minimap2 \
  --baseline build/window-alpha2/tevox --tevox ./tevox
```

最后一条命令可离线执行，要求输出目录尚不存在。两个配置的结果分别位于 `build/window-results/{asm10,asm5}/scores/summary.json`。核对每组的 `changed_calls` 和 `runs` 下的 `metrics.confusion`。绝对路径、运行时间和本地编译的二进制哈希可能不同。

## 证据边界

源端只保留冻结标签的 TE 区间，家族和方向未知。目标端合并已报告的比对区间并向两侧各扩 5 kb，仅保留完整落入区间的真实注释片段。两个配置使用相同的源序列，均对整套目标组装建单一索引。窗口复测不能替代[全基因组配对复测](external_v2.py)。

GIAB 子集仅含已知缺失阳性。小鼠使用 C57BL/6NJ 组装序列核对参考等位基因，以 CAST 品系的 PCR 标签评估状态。两组均经过严格筛选，无法估计全基因组准确率或验证多拷贝位点归属。
