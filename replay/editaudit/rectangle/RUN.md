# 矩形和双六位证书的复算

本附件与上一层的 `io.h`、`integer.cpp`、`verify.py` 和 `audit.py` 配合。执行前进入本目录，使用小端 Linux、Python 3.10 或更新版本和支持 C++20、OpenMP 的 GNU 编译器。把 `D` 指向外部证书目录，`sixfive` 与 `sixsix` 为两图，`candidate65` 与 `candidate66` 为两组权重、设置与候选势。只读使用这些大数组，无需 GPU 或额外 Python 包。建议本机安排四个 CPU 线程、约 16 GiB 可用内存。分阶段执行，避免同时载入不同组的状态和候选势。

```bash
export OMP_NUM_THREADS=4
python3 -B check.py "$D/sixfive" 5 --part graph > graph65.local.json
python3 -B check.py "$D/sixfive" 5 --part rows \
  --solution "$D/candidate65" --parameters pair65.json > certificate65.local.json

python3 -B check.py "$D/sixsix" 6 --part graph > graph66.local.json
python3 -B check.py "$D/sixsix" 6 --part rows \
  --solution "$D/candidate66" --parameters full66.json > certificate66.local.json
```

候选文件默认名为 `gpu.bin`。若实际由 CPU 提供，可用 `--vector generated.bin` 或其他真实文件名。脚本在私有临时目录以符号链接建立统一的只读文件名。两版整数证书只要求提供正势并验证全部行，无需重复其生成步骤。运行 `--part graph` 时无需候选势。省略 `--part` 时完整执行两个阶段，输出为上面两个 JSON 对象的合并。

```bash
python3 -B counterexamples.py "$D/sixfive" 5 6
python3 -B counterexamples.py "$D/sixsix" 6 6
python3 -B counterexamples.py "$D/extended" 5 5
python3 -B edgecases.py > edgecases.local.json
python3 -B powercheck.py ../results.json certificate65.json weights66.json certificate66.json \
  > powers.local.json
python3 -B - <<'PY'
import json
for key in ['graph65','graph66','certificate65','certificate66','powers','edgecases']:
    with open(key+'.json') as f, open(key+'.local.json') as g:
        if json.load(f)!=json.load(g):
            raise ValueError(key)
    print(key,'OK')
PY
```

[位串反例](counterexamples.json) 的三个条目与三个对应的输出逐项比较。脚本按先确定开头删除段，再增加中间匹配段的长度来寻找实例。没有主张在所有操作序列中长度最短。

## 文件接口

[主接口](../RUN.md) 的无符号整数和零起编号约定仍适用。状态的每条臂都使用 $32$ 位。低 $18$ 位是六个各宽三位的差分数字，空格记 $7$。其后六位历史位、三位计数、三位待决长度。计数上限为 $H$。在半径为六但 $H=5$ 的第一臂，第六位是否有效由第六滞后格或长度为六的待决段决定。

- 矩形图的行偏移文件为 `rows.bin`，无符号 $32$ 位。每个历史窗口含一个起始标记位，用 $7$ 位编码。该图含 `receipt.bin`，每行把终点和原始类别组成一个 $64$ 位整数，经逐弧混合得到行回执。
- 双六位图的行偏移文件为 `row64.bin`，无符号 $64$ 位。每个历史窗口用 $8$ 位编码。此处逐边核验原始表，没有使用行回执或 GPU 专用压缩产物。
- 两图都用 `to.bin` 和 `keys.bin` 的无符号 $32$ 位数组及 `symbols.bin` 的无符号 $16$ 位数组。原始类型字从低到高是第二侧历史窗、第一侧历史窗和操作编号。零窗口表示该侧本次没有消费位。
- 参数数组 `z` 和 `zz` 分别属于第一串和第二串。两者按支撑掩码升序排列。类型签名先取操作类，然后按第一侧、第二侧的顺序把每个自旋增量加一作为三进制数位。摘要中矩形签名宽八字节，双六位签名宽十六字节，两者都附加八字节的上取整权重。此兼容摘要仅用于比较，实际逐项取整检查不依赖摘要。
