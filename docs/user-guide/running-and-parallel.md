# 08 运行与并行计算

## 启动命令

```bash
build/babelsim-solve -case work/heat -run baseline
mpirun -np 4 build/babelsim-solve -case work/heat -run mpi4
build/babelsim-solve -case work/heat -check
build/babelsim-solve -case work/heat -show-config
```

-run 选择结果运行名。运行名和物理时间是两个概念。并行任务使用相同输入，框架按全局单元和面编号合并结果。ghostLayers 默认 3。

## 日志与状态

退出码 0 表示完成，1 表示输入或启动错误，2 表示未收敛或数值失败。检查日志中的时间、质量指标、线性残差和耦合条件。

## 并行对照

```bash
python3 tools/compare_parallel_results.py \
  work/heat/results/baseline/0.05 work/heat/results/mpi4/0.05 \
  --atol 1e-8 --rtol 1e-8
```

面场输出按全局面编号合并，分区交界面只保存一次。不同进程数可能改变加法顺序，应使用物理上合适的容差。
