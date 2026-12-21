# SENSAAS-Bioisostere 教程：以 7jjg_B_VCD.sdf 为例替换指定母核

> 依据：`SENSAAS-Bioisostere-documentation.pdf` 第 20–25 页教程流程。
> 运行环境：`mamba activate sensaas26`（Python 3.13 / RDKit 2026.09.2 / Open3D 0.20.0 / Perl 5.44）。
> 程序目录：`/public/gkxiao/software/sensaas-bioisostere`（下文记作 `$REPO`）。
> 本教程的实际运行目录：`/public/gkxiao/sensaas_test/tut_7jjg`，其中所有输出都是**真实运行结果**（seed 随机性见 §5.3）。

---

## 0. 一句话流程

```
examples/7jjg_B_VCD.sdf
        │  + list-atoms-7jjg_B_VCD.txt（9 个原子编号）
        ▼
perl lea3d-MAKE_FGTS_LIB.pl
        ├─► make_fgts_aggreg.sdf   参考分子拆成的 5 个片段
        └─► lib1.sdf               上述片段连接后的 4 个片段（其中 fgt 2 = 要替换的母核）
        ▼
perl sensaas-bioisostere.pl  examples/7jjg_B_VCD.sdf  lib1.sdf  2  db/test.sdf
        ▼
ordered-bioisosteres-lib.sdf + ordered-bioisosteres-lib-score.txt   （按 gfit+hfit 排序）
```

---

## 1. 准备

```bash
mamba activate sensaas26                      # 关键：脚本内部用 PATH 里的 python
export REPO=/public/gkxiao/software/sensaas-bioisostere
mkdir -p ~/work_7jjg && cd ~/work_7jjg
cp $REPO/examples/7jjg_B_VCD.sdf .
ls $REPO/db/                                  # 可选片段库：test / drug / drug2 / drug3 / pdb / pdb2 / pdb3.sdf
```

要点：

- 脚本靠 `$0` 找到同目录的其他脚本，所以**可以在任意工作目录用绝对路径调用**（如 `perl $REPO/xxx.pl`），但所有中间文件和结果都写到**当前目录**，同名会静默覆盖 → 每个项目单独建一个干净目录。
- 工作目录里不要预先放旧的 `lib1.sdf`、`filterx.sdf` 等文件，以免被当输入复用。
- 激活 `sensaas26` 后会自动设 `PYTHONWARNINGS=ignore::SyntaxWarning`，抑制旧脚本里几十行 `SyntaxWarning` 噪声（不影响结果）。

---

## 2. 第一步：把要替换的母核原子编号写进文件

### 2.1 看懂原子编号规则

**编号 = SDF 原子块里原子的序号，从 1 开始，氢原子也算一个原子。**

`7jjg_B_VCD.sdf` 是 1 个分子（名称 `VCD`，即 AZ20），共 **53 个原子 = 29 个重原子 + 24 个氢原子**，57 根键；重原子恰好是 1–29 号（30–53 号是氢）。所以要指定的 9 个原子编号就是：

```
2 3 4 5 18 20 21 22 23
```

**这 9 个原子组成了什么？**

| 编号 | 元素 | 归属 | 相邻重原子 | 说明 |
|---|---|---|---|---|
| 2 | C | 嘧啶环 | 3, 5 | 带 1 个 H（32 号） |
| 3 | C | 嘧啶环 | 2, 22(N), 18 | 连环丙基 |
| 4 | C | 嘧啶环 | 23(N), 10 | 连双环（吲哚 4-位） |
| 5 | C | 嘧啶环 | 2, 23(N), 24(N) | 连吗啉氮 |
| 22 | N | 嘧啶环 | 3, 4 | 环内 N |
| 23 | N | 嘧啶环 | 4, 5 | 环内 N |
| 18 | C | 环丙基 | 3, 20, 21, 29(S) | 连磺酰基 S29 |
| 20 | C | 环丙基（CH2） | 18, 21 | — |
| 21 | C | 环丙基（CH2） | 18, 20 | — |

即 **嘧啶环 + 环丙基** 构成的母核，它对分子其余部分有 **3 个接口**（这就是后面程序报 "3 substituants" 的含义）：

1. C5 — N24：连 2-甲基吗啉（N-连接）
2. C4 — C10：连吲哚/氮杂吲哚双环（C-连接）
3. C18 — S29：连 –SO2– 甲磺酰基（C-连接）

![图 1：参考分子 7jjg_B_VCD 的重原子编号，红色为要替换的 9 个母核原子](fig1_ref_atoms.png)

> 图 1 的画法见附录 A（RDKit 2D 描绘 + `atomNote` 标号）。

**自己核对编号**（用 `sensaas26` 的 python 运行；必须 `removeHs=False`，否则氢被删掉编号会变）：

```python
from rdkit import Chem
m = Chem.MolFromMolFile("7jjg_B_VCD.sdf", removeHs=False)
for a in m.GetAtoms():
    if a.GetAtomicNum() > 1:                     # 只看重原子
        print(a.GetIdx() + 1, a.GetSymbol(),
              [n.GetIdx() + 1 for n in a.GetNeighbors()])
```

### 2.2 把原子列表写进文件

```bash
printf '2 3 4 5 22 23 18 20 21\n' > list-atoms-7jjg_B_VCD.txt
cat list-atoms-7jjg_B_VCD.txt
# 2 3 4 5 22 23 18 20 21
```

格式要求（按 `lea3d-MAKE_FGTS_LIB.pl` 的读法）：

- **空格**分隔的纯数字，一行即可（多行也可以），顺序无关，末尾有无换行都行。
- 不要有逗号（写 `2,3,4` 会被当成一个带逗号的 token 而漏掉）、不要加 `#` 注释行——脚本里判断注释写成了 `if($_!=/^#/)`（应为 `!~`），注释行不会被跳过；虽然非数字 token 会被丢掉，但不要依赖这个 bug。

> 仓库 `examples/list-atoms-7jjg_B_VCD` 内容与此完全相同；自己写一份便于命名和留档。

---

## 3. 第二步：拆片段，得到含“待替换母核”的片段文件

```bash
perl $REPO/lea3d-MAKE_FGTS_LIB.pl 7jjg_B_VCD.sdf list-atoms-7jjg_B_VCD.txt
```

真实输出（耗时 0.2 s）：

```
lib1.sdf contains 4 fgts
list of atoms to match: 2 3 4 5 22 23 18 20 21 in 7jjg_B_VCD.sdf (fragmented in make_fgts_aggreg.sdf)
2 fragments match the list of atoms
Results:
lib1.sdf fgt 2 
make_fgts_aggreg.sdf 
```

生成两个文件：

### 3.1 `make_fgts_aggreg.sdf`：参考分子按环系/官能团切出的全部零件（5 个片段）

| fgt | SMILES（`*` = 连接点） | LISTATOM 数据块（组成原子） | 说明 |
|---|---|---|---|
| 1 | `*N1CCOC[C@H]1C` | `26 7 6 24 8 1 9` | 2-甲基吗啉（经 N24 连接） |
| 2 | `*c1cc(*)nc(*)n1` | `5 23 4 22 3 2` | 嘧啶环，3 个连接点 |
| 3 | `*C1(*)CC1` | `21 20 18` | 环丙基，2 个连接点 |
| 4 | `*c1cccc2[nH]ccc12` | `25 17 16 15 14 13 12 11 10` | 吲哚（4-位连接），单连接点 |
| 5 | `*S(C)(=O)=O` | `19 29 27 28` | 甲磺酰基（`*S` 是 S 连到母核的方向） |

![图 3：make_fgts_aggreg.sdf 的 5 个片段](fig3_fragments_aggreg.png)

### 3.2 程序是怎么匹配的

`lea3d-MAKE_FGTS_LIB.pl` 把名单里的 9 个原子与各片段的 `LISTATOM` 求交：

- 片段 2 含 `{2,3,4,5,22,23}` → 6/6 = **100%** 命中
- 片段 3 含 `{18,20,21}` → 3/3 = **100%** 命中
- 其余片段命中数 ≤ 50%，不参与

所以输出 **"2 fragments match the list of atoms"**，程序用 `lea3d-LINK_2MOL.pl` 把片段 2 和片段 3 沿接口连成一个片段，重排成新的片段库 `lib1.sdf`。

### 3.3 `lib1.sdf`：合并后的 4 个片段（**fgt 2 就是目标母核**）

| fgt | SMILES（`*` = 连接点） | 重原子数 | POINTS | ORIGIN（连接点 ↔ 参考原子） |
|---|---|---|---|---|
| 1 | `*N1CCOC[C@H]1C` | 7 | 4 | `24_5` |
| **2** | `*c1cc(C2(*)CC2)nc(*)n1` | **9** | `12-1-3` | **`18_29-5_24-4_10`** |
| 3 | `*c1cccc2[nH]ccc12` | 9 | 9 | `10_4` |
| 4 | `*S(C)(=O)=O` | 4 | 2 | `29_18` |

![图 4：lib1.sdf 的 4 个片段（fgt 2 为合并后的目标母核）](fig4_lib1.png)

- **fgt 2** 的 3 个 `*` 分别接在：环丙基 C1（对 S29）、嘧啶 C5（对 N24）、嘧啶 C4（对 C10）——与 2.1 节的三个接口一一对应。
- 所以后续命令行用 `lib1.sdf` + 编号 **`2`**。
- 输出里最后那一行 `make_fgts_aggreg.sdf` 是无条件打印的推荐提示，**以 "Results:" 下的 `lib1.sdf fgt 2` 为准**。

**查看片段长什么样**（可选）：

```python
from rdkit import Chem
for i, m in enumerate(Chem.SDMolSupplier("lib1.sdf", removeHs=True), 1):
    print(i, Chem.MolToSmiles(m),
          "| LISTATOM:", m.GetProp("LISTATOM").strip() if m.HasProp("LISTATOM") else "-",
          "| ORIGIN:", m.GetProp("ORIGIN") if m.HasProp("ORIGIN") else "-")
```

```
1 *N1CCOC[C@H]1C | LISTATOM: 26 7 6 24 8 1 9 | ORIGIN: 24_5
2 *c1cc(C2(*)CC2)nc(*)n1 | LISTATOM: 5 23 4 22 3 2 21 20 18 | ORIGIN: 18_29-5_24-4_10
3 *c1cccc2[nH]ccc12 | LISTATOM: 25 17 16 15 14 13 12 11 10 | ORIGIN: 10_4
4 *S(C)(=O)=O | LISTATOM: 19 29 27 28 | ORIGIN: 29_18
```

---

## 4. 第三步：筛选片段库 → 重组 → 最小化 → 重新对齐打分

```bash
perl $REPO/sensaas-bioisostere.pl 7jjg_B_VCD.sdf lib1.sdf 2 $REPO/db/test.sdf
```

参数含义：`<参考分子.sdf> <片段文件> <要替换的片段编号> <片段库.sdf>`。

真实输出（耗时 **1 min 18 s**）：

```
database lib address /public/gkxiao/software/sensaas-bioisostere/db/test.sdf 
perl scripts in /public/gkxiao/software/sensaas-bioisostere
SENSAAS-Bioisostere:
Target 7jjg_B_VCD.sdf 
4 fragments in lib1.sdf - referencex.sdf = libfgt_2.sdf contains the fragment to replace with 3 substituants
Library: 6 fragments in /public/gkxiao/software/sensaas-bioisostere/db/test.sdf having >= 3 substitution positions
Screening using metasensaas (option -s mean -l 2) 
4 built bioisosteres
Visualize the 4 aligned bioisosteres in ordered-bioisosteres-lib.sdf with PyMol (scores in ordered-bioisostere-lib-score.txt) - Selected fragments from lib are in ordered-filtered-fragments-lib.sdf (scores in ordered-filtered-fragments-lib-score.txt) 
```

> 中间会有 RDKit 的 `Warning: molecule is tagged as 2D, but at least one Z coordinate is not zero`（SDF 头部把 3D 分子标成 2D 的格式瑕疵，不影响计算）。

### 4.1 这几个数字代表什么

| 输出行 | 含义 |
|---|---|
| `4 fragments in lib1.sdf ... 3 substituants` | `lib1.sdf` 4 个片段；要替换的 fgt 2 有 3 个取代位（`nbx.py` 数出来的 `*` 数） |
| `Library: 6 fragments in db/test.sdf having >= 3 substitution positions` | 库 9 个片段中，取代位数 ≥3 的有 6 个（`filterx.py` 过滤，其余 3 个接不上 3 个取代位，直接淘汰） |
| `Screening using metasensaas (option -s mean -l 2)` | 用母核片段去库里做点云配准预筛：`-s mean` 取 source→target 与 target→source 双向分数的平均；`-l 2` 每对配准 2 轮取优（降低随机失手） |
| `4 built bioisosteres` | 预筛通过后，把每个命中片段按连接点重组回完整分子（`build-bioisostere.py` → `replacex.py` 把 X 换成 H → `lea3d-conformers.pl rdkitmin 1` 做 MMFF94 最小化）→ 4 个完整分子，再与参考分子整体重新对齐打分 |

### 4.2 输出文件

| 文件 | 内容 |
|---|---|
| `ordered-bioisosteres-lib.sdf` | **最终结果**：4 个对齐到参考分子的完整生物电子等排体，按分数降序。参考分子的坐标保持不变，每条记录带 `> <SENSAAS-SCORE>` 数据块（数值 = gfit+hfit） |
| `ordered-bioisosteres-lib-score.txt` | 排序表：`#Source_number gfit+hfit_score`，第一列是该分子在 `bioisosteres-lib.sdf` 里的**源编号**（不是名次） |
| `bioisosteres-lib.sdf` / `bioisosteres-lib-score.txt` | 排序前的同一批分子及分数 |
| `ordered-filtered-fragments-lib.sdf` / `-score.txt` | 从库里**被选中的片段**（已对齐到母核），及片段得分 |
| `fragments-lib.sdf` / `fragments-lib-score.txt` | `meta-sensaas` 预筛得到的全部片段（含未通过后续判据的） |
| `build-bioisostere.sdf` → `build-bioisostereH.sdf` → `build-bioisostereH-min.sdf` | 重组步骤的中间体：带 X 占位 → X→H → 力场最小化后 |
| `meta-sensaas_fgt.out` / `meta-sensaas_bioisostere.out` | 两次 `meta-sensaas` 的原始日志，每个分子对的 `gfit / cfit / hfit / gfit+hfit` 都在里面 |

### 4.3 结果（本次真实运行）

`ordered-bioisosteres-lib-score.txt`：

```
#Source_number gfit+hfit_score
1 1.554
2 1.410
4 0.648
3 0.621
```

| 排序 | SENSAAS-SCORE (gfit+hfit) | SMILES（去氢） | 用了哪个片段 | 解读 |
|---|---|---|---|---|
| **1** | **1.554** | `C[C@@H]1COCCN1c1cc(S(C)(=O)=O)nc(-c2cccc3[nH]ccc23)n1` | 库中 `*c1cc(*)nc(*)n1`（嘧啶，库编号 2） | 与母核的嘧啶部分同环系，只是**去掉了环丙基**、–SO2 直接连在环上。这不是新骨架（小库里恰好有同一环系），但形状/药效团最贴合 |
| **2** | **1.410** | `C[C@@H]1COCCN1c1nc(-c2cccc3[nH]ccc23)nc2c1ccn2S(C)(=O)=O` | 库中 `*c1nc(*)c2c(*)cn(*)c2n1`（吡咯并[2,3-d]嘧啶，库编号 3） | **真正的骨架跃迁**：吡咯并嘧啶替换"嘧啶+环丙基"，–SO2– 落在吡咯 N 上 |
| 3 | 0.648 | `C[C@@H]1COCCN1c1cccc2c1cc(-c1cccc3[nH]ccc13)n2S(C)(=O)=O` | 库中三取代吲哚片段（库编号 1） | N-磺酰基吲哚替换母核，分数低 |
| 4 | 0.621 | `[H]/N=c1\nc(N2CCOC[C@H]2C)cc(S(C)(=O)=O)n1-c1cccc2[nH]ccc12` | 库中 `*c1cc(*)n(*)/c(=N/[H])n1`（来自 MINOXIDIL，库编号 7） | 注意：产物是**亚胺式互变异构体**（`=N–H`），下游使用前需做互变异构规范化 |

![图 2：4 个重建并对齐后的生物电子等排体（分数为 gfit+hfit）](fig2_results.png)

**与文档/论文的对照**：

- 文档说该示例最好的命中是 `AD1058`（gfit+hfit≈1.54），结构为 `C[C@@H]1COCCN1c1nc(-c2ccnc3[nH]ccc23)nc2c1ccn2S(C)(=O)=O`。
- 本次在小库 `db/test.sdf`（只有 9 个片段）上跑：**第 2 名 1.410 与 AD1058 的差别只在吲哚的 4-位**——AD1058 是 7-氮杂吲哚（`c2ccnc3[nH]ccc23`），而测试库里只有普通吲哚片段（`*c1cccc2[nH]ccc12`），所以得到的是 **des-aza 类似物**。要命中与 AD1058 完全相同的结构，需换更大的库（`drug*`/`pdb*`），或者把含 7-氮杂吲哚的片段加入库。
- 文档中那个 1.54 的数值对应的分子在不同运行里可能落在第 1 或第 2（见 §5.3 随机性），**以结构和分数一起看为准**。

---

## 5. 注意事项

### 5.1 换库的规模与耗时

`filterx.py` 先按"取代位 ≥ 3"过滤库（很快，1–2 s），只有通过的片段才进入耗时的配准。本机实测（`nbx=3`）：

| 库 | 片段总数 | 取代位 ≥3（进入配准） | 预估总耗时（按 9 片段/78 s 折算） |
|---|---|---|---|
| `test.sdf` | 9 | 6 | ~1 min（实测 78 s） |
| `drug.sdf` | 4378 | 854 | ~2 h |
| `drug2.sdf` | 2542 | 1223 | ~3 h |
| `drug3.sdf` | 2458 | 1181 | ~3 h |
| `pdb.sdf` | 7990 | 1538 | ~3.5 h |
| `pdb2.sdf` | 8678 | 4142 | ~10 h |
| `pdb3.sdf` | 10333 | 5231 | ~12 h |

> 文档的经验值是"500 片段 ≈ 1 小时"，与上表一致。大库建议用 `nohup`/`tmux` 挂后台跑，并把工作目录放在有足够空间的盘上（每轮结果 sdf 含对齐坐标）。

### 5.2 常见坑

- **原子编号含氢**：本文件 53 个原子（29 重原子 + 24 氢）。若你的 SDF 是 RDKit 默认 `removeHs` 存出来的，编号会完全不同——一定要用 **same file、removeHs=False** 数编号，或让分子 viewer 显示 atom serial。
- **编号是 1-based**，且是 **SDF atom block 的顺序**，不是原子名/残基号。
- **片段文件+编号要配套**：`lea3d-MAKE_FGTS_LIB.pl` 的 Results 说 `lib1.sdf fgt 2` 就传 `lib1.sdf 2`；若名单里的原子只落在 1 个原始片段中，不会生成 `lib1.sdf`，Results 会直接给 `make_fgts_aggreg.sdf fgt N`，那就用 `make_fgts_aggreg.sdf N`。（若拿 `make_fgts_aggreg.sdf 2` 去跑，替换的只是嘧啶环本身、不含环丙基——两种定义都可以，看你想要哪种骨架跃迁。）
- **gfit+hfit 的分数范围 0–2**：gfit 是形状几何拟合、hfit 是颜色（药效团特征）拟合，各 0–1。论文一般以 **gfit+hfit ≥ 1** 作为"命中"的经验阈值；但这一步的 `ordered-catsensaas.py` 在默认调用下 cutoff=0，**低于 1 的也会输出**（本例第 3、4 名 0.65/0.62 就是），需要使用者按分数和化学合理性自己筛。
- **化学合理性要人看**：片段来自分子库（如本例 MINOXIDIL 的亚胺互变异构体），重建出的分子可能有互变异构/价态/立体化学的意外，机器学习/下游使用前请用 RDKit 做标准化（互变异构规范化、电荷、去盐等）。

### 5.3 随机性

`meta-sensaas` 的点云配准包含随机采样（RANSAC + 随机体素/点），同一命令多次运行：

- **top-1 稳定**：本例多次运行 top-1 都是去环丙基嘧啶类似物，分数 1.54–1.55；
- 其余名次/分数有波动：同一个吡咯并嘧啶片段，一次运行 0.856（另一种连接方式）、另一次 1.410（连接方式不同）；库片段的预筛分数也会变（如库编号 3：0.988 vs 1.442）。

建议：对重要项目重复跑 2–3 次，取"多次都排在头部且结构一致"的结果；不要只看单次的第 2、3 名。

---

## 6. 完整复现命令（可直接复制）

```bash
mamba activate sensaas26
export REPO=/public/gkxiao/software/sensaas-bioisostere
mkdir -p ~/work_7jjg && cd ~/work_7jjg

# 1) 参考分子 + 原子列表文件
cp $REPO/examples/7jjg_B_VCD.sdf .
printf '2 3 4 5 22 23 18 20 21\n' > list-atoms-7jjg_B_VCD.txt

# 2) 拆片段 -> 得到 lib1.sdf（fgt 2 = 要替换的母核）
perl $REPO/lea3d-MAKE_FGTS_LIB.pl 7jjg_B_VCD.sdf list-atoms-7jjg_B_VCD.txt

# 3) 筛选 + 重组 + 最小化 + 重新对齐（小库 test.sdf ~1.3 min；大库见 §5.1）
perl $REPO/sensaas-bioisostere.pl 7jjg_B_VCD.sdf lib1.sdf 2 $REPO/db/test.sdf

# 4) 查看结果
cat ordered-bioisosteres-lib-score.txt
python - <<'PY'
from rdkit import Chem
for i, m in enumerate(Chem.SDMolSupplier("ordered-bioisosteres-lib.sdf", removeHs=False), 1):
    if m is None: continue
    print("%2d  %6s  %s" % (i, m.GetProp("SENSAAS-SCORE"), Chem.MolToSmiles(Chem.RemoveHs(m))))
PY
```

预期第 4 步输出（与 §4.3 一致）：

```
 1   1.554  C[C@@H]1COCCN1c1cc(S(C)(=O)=O)nc(-c2cccc3[nH]ccc23)n1
 2    1.41  C[C@@H]1COCCN1c1nc(-c2cccc3[nH]ccc23)nc2c1ccn2S(C)(=O)=O
 3   0.648  C[C@@H]1COCCN1c1cccc2c1cc(-c1cccc3[nH]ccc13)n2S(C)(=O)=O
 4   0.621  [H]/N=c1\nc(N2CCOC[C@H]2C)cc(S(C)(=O)=O)n1-c1cccc2[nH]ccc12
```

（顺序/数值允许 §5.3 范围内的波动。）

### 可视化（可选）

```bash
pymol 7jjg_B_VCD.sdf AD1058.sdf ordered-bioisosteres-lib.sdf
# 在 PyMOL 里把 7jjg_B_VCD 设为绿色、hit 设为品红，即可看到骨架叠合
```

也可以直接用 RDKit 画 2D（图 2 即如此，见附录 A 的 `fig2` 代码）。

---

## 附录 A：本教程四张图是怎么画的

```python
from rdkit import Chem
from rdkit.Chem import Draw
from rdkit.Chem.Draw import rdMolDraw2D

# 图 1：参考分子 + 重原子编号（本文件重原子恰好 1-29 号 = SDF 序号）
m = Chem.MolFromMolFile("7jjg_B_VCD.sdf", removeHs=True)
for a in m.GetAtoms():
    a.SetProp("atomNote", str(a.GetIdx() + 1))
sel = [2, 3, 4, 5, 18, 20, 21, 22, 23]
d = rdMolDraw2D.MolDraw2DCairo(1200, 900)
rdMolDraw2D.PrepareAndDrawMolecule(d, m, highlightAtoms=[i - 1 for i in sel],
                                   highlightAtomColors={i - 1: (1.0, 0.55, 0.55) for i in sel})
d.FinishDrawing()
open("fig1_ref_atoms.png", "wb").write(d.GetDrawingText())

# 图 2：4 个结果 + 分数
mols = list(Chem.SDMolSupplier("ordered-bioisosteres-lib.sdf", removeHs=True))
legs = ["#%d  (gfit+hfit = %s)" % (i + 1, x.GetProp("SENSAAS-SCORE")) for i, x in enumerate(mols)]
Draw.MolsToGridImage(mols, molsPerRow=2, subImgSize=(620, 420), legends=legs).save("fig2_results.png")
```

## 附录 B：本教程的产物目录

`/public/gkxiao/sensaas_test/tut_7jjg/`：

```
7jjg_B_VCD.sdf                     参考分子（拷贝）
list-atoms-7jjg_B_VCD.txt          原子列表：2 3 4 5 22 23 18 20 21
lib1.sdf / make_fgts_aggreg.sdf    拆片段结果（4 / 5 个片段）
ordered-bioisosteres-lib.sdf       最终对齐结果（4 个，带 SENSAAS-SCORE）
ordered-bioisosteres-lib-score.txt 分数表
ordered-filtered-fragments-lib.*   选中的片段及分数
bioisosteres-lib.* / fragments-lib.*  排序前结果 / 预筛片段
build-bioisostere*.sdf             重组中间体
meta-sensaas_fgt.out / meta-sensaas_bioisostere.out  原始日志
step1.log / step2.log              两步的终端输出
fig1_ref_atoms.png ... fig4_lib1.png  配图
```
