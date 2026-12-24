# BabelSim 开发指南

[文档首页](../README.md) · [用户手册](../user-guide/README.md) · [配置参考](../reference/README.md)

本指南面向用 BabelSim 编写新方程、耦合算法或独立计算程序的开发者。框架的开发入口是一个求解器 main.cpp 和一个清晰的 .bs 算例，不要求额外描述文件。

| 阅读顺序 | 内容 |
| --- | --- |
| 01 [架构与维护边界](architecture.md) | 模块职责、数据所有权、公开接口与后端生命周期 |
| 02 [公开 C++ 接口](public-api.md) | Case、Field、math、equ、时间历史、诊断和错误状态 |
| 03 [新增与调用求解器](extending-solvers.md) | 单文件求解器、算例组织、注册与独立工程 |
| 04 [验证与回归](verification.md) | 测试目标、失败路径、并行一致性和物理证据范围 |
| 05 [文档维护](documentation.md) | 源码依据、目录规则、示例检查 |
| 高级 [时间推进与关联历史](time-integration.md) | 公共时间权重、预测、历史同步与可选步骤回滚 |
| 维护 [框架源码阅读与修改](framework-maintenance.md) | 非 Physics 实现的调用链、数学符号、MPI 数据流和维护规则 |
| 高级 [性能测量](performance.md) | 固定工作量、计时、并行与内存证据 |
| [后端速度对照研究](backend-study.md) | 400 × 400 方腔、百万单元圆柱和 OpenFOAM v2512 配对结果 |
| [多核计算阶段对照](backend-comparison.md) | 相同网格下 1、2、4、8 核计算时间、场误差、紧凑数据与复现脚本 |
| 高级 [图分区模型](partitioning.md) | 合法网格图、分区候选与负载比较 |

示例目录包含直接构建的 C++ 源文件、生成完整算例的 Python 脚本和自动验证入口。代码通过普通 C++ 循环明确决定装配、求解、耦合、接受及写出时机。
