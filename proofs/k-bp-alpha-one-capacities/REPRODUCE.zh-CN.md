# 复算曲率一的精确贪心比

[English](REPRODUCE.md) · **简体中文** · [任意容量定理](general.zh-CN.md) · [四个等容量](four-equal.zh-CN.md) · [容量 (2, 2, 5)](unequal-example.zh-CN.md)

使用 Python 3.10 或更高版本。求值程序对给定整数容量枚举定理中的有理价格剖面。证书检查器精确核验两个算例的切割不等式和付款表。两份程序均只用标准库。[求值程序](endpoint-chains.py) · [精确证书检查器](verify-certificates.py)

```sh
python -B endpoint-chains.py --self-test
python -B endpoint-chains.py 3,3,3,3 3/4
python -B endpoint-chains.py 2,2,5 1/2
python -B verify-certificates.py
```

两个算例的精确最坏比分别为 $`43/345`$ 和 $`61/279`$。求值程序也输出取到最大值的价格剖面及其三个权重。

可用 NumPy 和 SciPy 另行复算 88 组参数，以原共享权重线性规划的数值解核对精确逆系数。[原规划对照](verify-original-lp.py) · [串行截止定理](../k-bp-fixed-n-directions/serial.zh-CN.md)

```sh
python -B verify-original-lp.py
```
