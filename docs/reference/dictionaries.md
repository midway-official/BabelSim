# 算例字典参考

## 标准目录

```text
case/
├── case.bs
├── mesh/                 # 一个 .mesh 文件
├── fields/initial/       # 初始场文件
├── physics/model.bs      # 一个物性字典
├── numerics/methods.bs
├── numerics/solution.bs
├── control.bs
└── output.bs
```

采用该目录时，`case.bs` 只需声明求解器：

```text
solver heat
```

多个网格或物性字典会造成自动发现歧义。此时显式指定路径，路径相对于算例根目录：

```text
solver heat
mesh mesh/copper.mesh
physics physics/copper.bs
```

```bash
babelsim-solve -case case -check
babelsim-solve -case case -show-config
babelsim-solve -case case -run baseline
```

`-check` 使用正式求解器的模型约束检查字段、边界、方程和配置。`-show-config` 还会打印生效值、默认值和来源。

配置文件按行解析。`#` 开始注释，花括号组织命名块，块路径在内部展开为点号分隔的键。重复项、未知键、缺少必需值和错误数值都会报告文件名与行号。

## control.bs

```text
startTime 0
endTime 1
deltaT 0.01
```

`deltaT` 必须为正数，`endTime` 不得早于 `startTime`。Euler 和 BDF2 都可截短最后一步到 `endTime`。BDF2 的第一步自动以 Euler 启动。

## output.bs

```text
run baseline
directory results
writeInterval 10
writeFields T U p
excludeFields pPrime
```

`run` 是默认运行名，可由求解器的 `-run` 覆盖。结果位于 `results/<run>/`。已保存的物理时刻位于 `results/<run>/<time>/`，最近一次显式写出的快照位于 `results/<run>/rank-*/`。

默认写出输入文件加载的场。求解器可以推荐额外字段。设置 `writeFields` 后只写该列表。也可按位置使用 `cellFields` 和 `faceFields`，二者不能与 `writeFields` 混用。`excludeFields` 总是排除字段，优先级最高。

```text
cellFields U p k omega
faceFields phi
boundaryFields p U
patches inlet outlet wall
```

边界输出使用指定场在列出的物理 patch 上的值。

### monitor 监测量

```text
monitor outletFlow {
    type fluxSum
    field phi
    patch outlet
    interval 1
}

monitor pressureDrop {
    type pressureDifference
    field p
    patches inlet outlet
    interval 5
}
```

监测量写入 `results/<run>/monitors/<name>.csv`。支持 `probe`、`residual`、`fluxSum`、`surfaceAverage`、`surfaceIntegral`、`pressureDifference`、`pressureForce` 和 `pressureMoment`。`probe` 需要 `position (x y z)`，`residual` 需要求解器注册同名指标。`fluxSum` 接受已经乘过面积的面标量通量。`pressureDifference` 需要两个 patch。`pressureMoment` 需要压力场和参考位置。所有 monitor 都可设置正整数 `interval`。

## case.bs 的 restart

Snapshot 重启加载指定时刻的场值：

```text
restart {
    run baseline
    time latest
    mode snapshot
    fields U p
}
```

`fields` 可省略，默认恢复所有输入文件加载的场。Checkpoint 恢复全部场和历史，不可同时列出 `fields`：

```text
restart {
    run baseline
    time latest
    mode checkpoint
}
```

通过 output 中的 `checkpointInterval` 设置检查点间隔。检查点保存在 `results/<run>/checkpoints/<time>/`，会恢复已登记的时间历史。Checkpoint 重启必须使用相同的时间离散方法，并由求解器重新登记对应历史场。两种重启方式都按全局编号读取数据。

## physics 参数

标量、整型、布尔和字符串可以按键和值声明。结构化参数支持向量、张量和数值列表：

```text
density 1
gravity (0 -9.81 0)
conductivity (10 0 0  0 20 0  0 0 30)
values (1 2 3 4)
sourceTable data/source.csv
```

表格第一列为坐标，后续列为数值。行必须按坐标严格递增，查询时线性插值，超出范围时取端点值。

## field 文件

```text
field T {
    type scalar
    location cell
    internal uniform (0)
    boundary {
        hot  { type fixedValue value uniform (1) }
        cold { type fixedValue value uniform (0) }
        wall { type zeroGradient }
    }
}
```

`value uniform (...)` 表示常量边界值。`value table file.csv` 按时间插值。`value file face.csv` 按全局面编号读取空间边界值。内置边界类型包括 `fixedValue`、`fixedGradient`、`zeroGradient`、`symmetry` 和 `inletOutlet`。`inletOutlet` 需要物理模型提供边界通量上下文。
