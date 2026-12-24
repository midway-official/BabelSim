# 命令行参考

[配置参考](README.md) · [运行手册](../user-guide/running-and-parallel.md)

## babelsim-solve

```text
build/babelsim-solve -case <case-directory> [-run <name>] [-check] [-show-config] [-performance <directory>]
build/babelsim-solve -describe <solver> [-format markdown|json]
build/babelsim-solve -template <solver> -output <new-directory>
build/babelsim-solve -list
```

| 参数 | 含义 |
| --- | --- |
| `-case` | 读取该目录下的算例配置 |
| `-run` | 覆盖 `output.bs` 的运行名，默认使用该文件中的 `run` |
| `-check` | 解析配置、网格、场、边界和模型约束后退出，不启动计算 |
| `-show-config` | 执行相同的预检查，并打印最终配置值和来源 |
| `-performance` | 将每个进程的性能 JSON 写到指定目录 |
| `-describe` | 查询已注册求解器及其配置说明 |
| `-template` 与 `-output` | 为指定求解器生成新算例模板，不覆盖已有目录 |
| `-list` | 列出本程序中注册的求解器 |

`-check` 和 `-show-config` 需要配合 `-case`，两者不可同时使用。解析器拒绝重复和未知参数。求解器注册名区分大小写。程序成功返回 0，输入或启动错误返回 1，求解未收敛或数值失败返回 2。

运行名用于隔离不同计算结果，例如 `baseline`、`mpi4` 或 `dt005`。它不表示物理时间，也不触发重启。继续计算由 `case.bs` 的 `restart` 块控制。

外部示例程序使用同一套运行入口参数，但只包含链接到该程序中的注册项。只链接 `libbabelsim.a` 的自定义程序不会自动拥有正式求解器注册项。

## babelsim-post

```text
build/babelsim-post -case <case-directory> [-run <name>] [-time <number|latest|all>] -format <vtk|tecplot> [...]
```

`-run` 选择计算运行名，默认使用 `output.bs` 中的 `run`。`-time` 选择该运行中的物理时刻，默认 `latest`。`all` 导出所有数值时刻。`-format` 至少指定一种格式，可同时指定 `vtk` 和 `tecplot`。后处理以单进程读取各 rank 的结果，不需用 `mpirun` 启动。

```bash
build/babelsim-post -case work/heat -run baseline -time all -format vtk
build/babelsim-post -case work/heat -run baseline -time 0.05 -format vtk tecplot
```

VTK 序列会生成 `post/<run>/series.pvd` 和逐时刻 `.vtu` 文件。Tecplot 使用 `.dat` 扩展名。路径选择不会把运行名和物理时刻混在同一个参数中。

## 手册示例生成器

```bash
python3 docs/examples/create_case.py --template heat --output work/heat
```

`--template` 必需，可选 `heat`、`transport`、`simple`、`piso`、`custom-heat`、`coupled`。`--output` 必需，指定新算例目录。已有目录或符号链接不会被覆盖。前四种使用正式求解器，后两种使用[示例程序](../examples/README.md)。

```bash
make -f docs/examples/Makefile -j4
python3 docs/examples/verify_examples.py --output build/docs-refresh
```

示例 Makefile 从项目根目录执行，复用根 Makefile 的库与链接依赖。验证工具使用默认 `build/` 中的程序，创建独立目录并保留日志、输入和报告。

## 常用维护命令

```bash
./dependencies/install.sh --help
python3 tools/check_docs.py --json build/docs-refresh/docs-check.json
python3 tools/check_docs.py --delivery-only --json build/docs-refresh/delivery-check.json
python3 tools/compare_parallel_results.py --help
```

安装参数见[安装手册](../user-guide/installation.md)。正式求解程序不提供 `--help`、`--version` 或命令行字典覆盖选项。
