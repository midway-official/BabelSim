# 09 结果读取、后处理与重启

## 结果目录

一次瞬态运行按运行名保存时间序列，另保留最近一次显式写出的快照：

```text
results/
└── baseline/
    ├── 0.01/
    ├── 0.02/
    ├── 0.03/
    └── rank-0000/        # 最近一次快照
```

每个快照含元数据、网格几何和按全局编号写出的场数据。单元场和面场都可写出。MPI 分区文件只包含该进程拥有的实体，跨进程数读取会按全局编号重组。

## 选择运行与物理时刻

求解时用 `-run` 选择运行名，后处理时分别指定运行名和物理时刻：

```bash
build/babelsim-solve -case case -run baseline
babelsim-post -case case -run baseline -time latest -format vtk
babelsim-post -case case -run baseline -time all -format vtk
babelsim-post -case case -run baseline -time 0.05 -format vtk
```

`latest` 选择该运行最近保存的时间，`all` 导出整个时间序列。后处理检查字段列表、分区、全局编号和网格几何。

## 在 C++ 中读取结果

```cpp
auto results = io::openResults(problem, "baseline");
auto times = results.times();
auto frame = results.latest();
const auto& T = frame.scalarField("T");
const auto& U = frame.vectorField("U");
auto frame05 = results.at(0.05);
```

读取结果得到全局编号布局的数据帧，可用于后处理、分析和快照重启。

## 从 Snapshot 重启

Snapshot 保存场值，适合可视化、分析或重新初始化。通过 `case.bs` 指定运行、时刻和要恢复的场：

```text
solver heat

restart {
    run baseline
    time 0.03
    mode snapshot
    fields T
}
```

若省略 `fields`，恢复所有由输入文件加载的场。恢复时刻会成为新计算的起始物理时刻，`control.bs` 中的 `endTime` 仍需晚于它。Snapshot 不保存积分历史，因此 BDF2 会重新以 Euler 建立历史层。

## 从 Checkpoint 继续计算

Checkpoint 保存继续计算所需的场、时间步信息和已登记的时间历史。配置定期写出：

```text
# output.bs
run baseline
writeInterval 10
checkpointInterval 10
```

Checkpoint 位于 `results/<run>/checkpoints/<time>/`。重启时指定同一运行和检查点时刻：

```text
solver heat

restart {
    run baseline
    time latest
    mode checkpoint
}
```

Checkpoint 会恢复全部场和历史，不能同时列出 `fields`。求解器必须登记与检查点匹配的历史场，并继续使用相同的时间离散方法。结果按全局编号恢复，因此允许更改 MPI 进程数。起始时间由检查点提供，`endTime` 设置为希望继续到达的物理时刻。

Snapshot 与 Checkpoint 的用途不同。需要仅重用场值时选 Snapshot，需要保留 BDF2 等算法时间历史时选 Checkpoint。
