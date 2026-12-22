# DSL 重构记录

[开发指南](README.md) · [配置与单文件求解器](module-descriptions.md) · [时间推进](time-integration.md)

当前 DSL 的核心约定是单文件求解器。算法流程、实际参数读取、场加载、方程创建和时间推进都位于同一个 main.cpp。框架只负责解析 .bs、记录已消费设置、检查初始化状态和执行通用 IO。

## 已完成的重构

- 删除求解器和 RANS 模型的额外描述源文件。
- 删除参数结构与描述键之间的重复绑定。
- 让标准算例使用约定目录，case.bs 默认只声明 solver。
- 统一使用块式 methods.bs 和 solution.bs。
- 只对方程实际装配的项读取离散设置。
- 让时间方法由求解器在读取时声明支持集合，不支持时直接报错。
- 让 output、restart、result reader 使用当前格式。
- 删除旧模块描述注册、旧点分隔输入和旧结果版本读取分支。
- 让模板文件作为普通算例文本打包，不再从描述对象生成设置。

## 推荐开发路径

    src/physics/my_solver/main.cpp
    cases/my_case/case.bs
    cases/my_case/physics/model.bs
    cases/my_case/numerics/methods.bs
    cases/my_case/numerics/solution.bs

求解器源码读取的每个键都应在算例文件中出现。可选设置使用明确的框架回退值，算法必需设置使用无回退读取。数值范围、单位和物理可行性不由隐藏的描述文件决定，而是在算法初始化时直接检查。

## 验证范围

修改配置或公开接口后，至少运行：

    make test-architecture
    make test
    make test-workflow
    make test-external
    make test-case-templates

这些测试覆盖块式配置、单文件求解器、算例模板、输出与重启接口、串并行一致性以及公开头文件边界。构建和接口测试不等于空间精度或工程物理认证。
