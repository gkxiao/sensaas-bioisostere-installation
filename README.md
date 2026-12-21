# SENSAAS 环境安装要求

实测平台：linux-64（glibc ≥ 2.17，manylinux2014），Ubuntu 24.04，Python 3.7.12。

## 1. 建环境（conda / mamba）

```bash
mamba env create -f environment.yml     # 约 75 s；环境名 sensaas
mamba activate sensaas
bash install.sh                         # 约 20 s；装 open3d 并自检
```

> 注意：`mamba env create` 遇到同名环境会**先删再建**，不要在已装好的环境上跑。
> 不想用 yml 就手工：
> ```bash
> mamba create -n sensaas -c conda-forge python=3.7.12 numpy=1.21.6 perl pip -y
> mamba activate sensaas
> pip install -r requirements.txt
> pip install --no-deps open3d==0.12.0
> ```

## 2. 为什么 open3d 要单独一条 `--no-deps`

`open3d==0.12.0` 的 METADATA 写着 `Requires-Dist: sklearn`（已废弃的占位包，pip 解析到它时
`metadata-generation-failed`，直接 `pip install open3d==0.12.0` 会失败）。open3d 真实依赖
（matplotlib / pandas / ipywidgets / traitlets / addict / plyfile / PyYAML / tqdm / scikit-learn）
已在 requirements.txt 列全，故 `--no-deps` 安全。wheel 为 `open3d-0.12.0-cp37-cp37m-manylinux2014_x86_64.whl`；
只有 cp37 的 wheel，所以 python 必须是 3.7。

## 3. 固定版本

- conda：python 3.7.12 / numpy 1.21.6 / perl 5.44.0
- pip：rdkit-pypi 2022.9.5 / open3d 0.12.0 / scikit-learn 1.0.2 / scipy 1.7.3 / pandas 1.3.5 /
  matplotlib 3.5.3 / ipywidgets 7.7.5 / widgetsnbextension 3.6.10 / traitlets 5.9.0 /
  addict 2.4.0 / plyfile 0.9 / PyYAML 6.0.1 / tqdm 4.68.2
- numpy 走 conda（1.21.6），不要用 pip 的 numpy。

## 4. 自检

```bash
python -c "import numpy, rdkit, open3d, sklearn, scipy; print(numpy.__version__, rdkit.__version__, open3d.__version__, sklearn.__version__)"
# 期望: 1.21.6 2022.09.5 0.12.0 1.0.2

python /public/gkxiao/software/sensaas-py/sensaas.py sdf \
  /public/gkxiao/software/sensaas-py/examples/IMATINIB.sdf sdf \
  /public/gkxiao/software/sensaas-py/examples/IMATINIB_mv.sdf slog.txt optim
tail -1 slog.txt        # 期望 gfit= 1.000 cfit= 0.995 hfit= 0.987 gfit+hfit= 1.987

python /public/gkxiao/software/sensaas-flex/sensaasflex.py \
  /public/gkxiao/software/sensaas-flex/examples/P04035-7.sdf \
  /public/gkxiao/software/sensaas-flex/examples/P04035-7-confs1.sdf
cat slogflex            # 期望 Best: gfit+hfit= 0.899
```

## 5. 代码侧必要补丁（本机三个仓库已打好，均留 `.orig` 备份）

1. `chmod +x *.py *.pl`
2. `meta-sensaas.py` / `meta-sensaasflex.py` / `sensaasflex.py` 的 linux/darwin 分支，调用子脚本处改成 `"python " + ...`（原代码直接执行脚本、依赖 shebang `#!/usr/bin/python3.7`，绝对路径在本机不存在）。`sensaasflex.py` 中 `lea3d-*.pl` 同理改成 `"perl " + ...`。
3. `sensaas-bioisostere.pl` 第 62 行的 `–s mean` 是 en-dash（U+2013）不是连字符，`-s mean` 未生效（score_type 静默退回 source）→ 改成 `-s mean`。

## 6. 运行方式
`sensaas-bioisostere`算例运行方式：
```bash
source /public/gkxiao/bin/mamba_init.sh && mamba activate sensaas
cd /public/gkxiao/sensaas_test/ex2
perl /public/gkxiao/software/sensaas-bioisostere/sensaas-bioisostere.pl \
  /public/gkxiao/software/sensaas-bioisostere/examples/7jjg_B_VCD.sdf lib1.sdf 2 \
  /public/gkxiao/software/sensaas-bioisostere/db/test.sdf
```

## 7. 迁移到最新的平台，减少维护成本
[sensaas26](https://github.com/gkxiao/sensaas26)是把 [SENSAAS](https://github.com/SENSAAS) 家族的 4 个工具（sensaas、sensaas-bioisostere、sensaas-py、sensaas-flex） 迁移到 Python 3.13 + RDKit 2026.09.2 + NumPy 2.5.5 + Open3D 0.20.0 的版本，推荐使用。教程：[tutorial_7jjg](https://github.com/gkxiao/sensaas-bioisostere-installation/tree/main/tutorial_7jjg)
