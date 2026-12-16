# 复算方法

在支持小端整数的 Linux 或 WSL 中使用 Python 3.10 或更新版本、带 OpenMP 的 GNU C++20。全部脚本只读证书数据，编译后的程序写入系统临时目录，无需 GPU 或第三方 Python 包。双历史版本的峰值内存建议预留约 6 GiB。大数组由配套的原构图与制证程序产生，未放入本附件。无需执行公开压缩包内的程序。

在本目录下，把环境变量 `D` 指向包含四个数据子目录的目录。`base`、`extended` 是 $H=4,5$ 的图，`orig`、`candidate5b` 是有理权重、设置和待验势。下面的命令会输出 JSON。去掉 `--replay` 仍会验证所有状态、边、正势、整数行、权重与负控，只略去势的逐次生成及中间的第 $280$ 步检查。

```bash
OMP_NUM_THREADS=4 python3 -B verify.py \
  "$D/base" "$D/extended" "$D/orig" "$D/candidate5b" \
  --replay > local-results.json
python3 -B -c 'import json as j; assert j.load(open("local-results.json"))==j.load(open("results.json"))'
```

复核已实际分开运行完整转移、两次逐步重建和快速入口。完整报告把逐步重建结果合入快速入口生成的 JSON，合入前逐项检查共同字段一致。五位图按另一实现的完整 CPU 结果和同参数的 GPU 结果逐字节对应，验证程序自身只用 CPU。这里把势作为候选证书输入，其来源不影响严格逐行检验。

## 参数和输入接口

- 图目录的 `states.bin` 为每状态一个 $64$ 位字，两臂各占 $32$ 位。低半字是第一串。各臂低 $21$ 位存五格，宽度依次为 $3,4,4,5,5$ 位，全一为空格。非空值为 $2A-\mathbf1_{\{o<0\}}$。其后 $5$ 位最近历史、$3$ 位已消费计数上限、$3$ 位待决长度。
- `rows.bin`、`to.bin`、`keys.bin` 均为无符号 $32$ 位。`symbols.bin` 为无符号 $16$ 位。每一行的起止偏移为 `rows[i]` 和 `rows[i+1]`，终点为 `to[j]`，原始类型为 `keys[symbols[j]]`。类型从低到高含第二串窗口 $7$ 位、第一串窗口 $7$ 位、操作类 $2$ 位。窗口零值表示不消费，正值由一个起始标志位和实际位串组成，最新位为最低位。
- `receipt.bin` 为每行兼容摘要，尾随顶点数和边数，均为无符号 $64$ 位。`weights.bin` 和 `potential.bin` 分别按类型编号和状态编号存无符号 $64$ 位整数。`settings.txt` 中依次为 $b$、初始势、步数。原始数据若把 GPU 候选命名为 `gpu.bin`，可在独立目录中把该文件以符号链接映射为 `potential.bin`，并链接同组的权重与设置。
- [四位参数](h4.json) 来自公开文档。 [五位参数](h5.json) 固定为本地候选。整数坐标默认分母为 `scale`，也可用二元整数数组表示单个有理数。正权要求 $x>1$、$0<t<1$，并限制 $1\le b\le50$。五位特征的掩码按数值递增，见 [结果文件](results.json) 中的 `masks`。
- [整数程序](integer.cpp) 可接收同格式的其他正势。要检查不同的五位参数和目标，只需使用对应的设置、权重和势文件，并独立指定参数。下例中的 `P` 代表参数文件，`S` 为制证目录，`A` 是十进制或分数表示的目标下界。

```bash
g++ -std=c++20 -O3 -fopenmp integer.cpp -o /tmp/check-edit-rows
OMP_NUM_THREADS=4 /tmp/check-edit-rows "$D/extended" "$S" > candidate.json
python3 -B audit.py "$D/extended" "$S" "$P" candidate.json "$A"
```

普通图的本地核验验证了输入摘要和兼容回执，未重新制作公开仓库存档中的总摘要。所有状态和行号从 $0$ 起。`status_frequency` 第 $0$ 至 $4$ 项依次为获准、仅严格下降、仅平价提前、二者都有、相邻反向间隙。末三项预留并为零。`letter_accepted` 按 $00,11,01,10,D0,D1,I0,I1$ 排列。`M` 在位串证据中表示对角步，可匹配也可错配。`negative_controls` 内的报错文字表示预期拒绝。
