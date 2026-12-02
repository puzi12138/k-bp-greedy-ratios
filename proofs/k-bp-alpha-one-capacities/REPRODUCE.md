# Reproduce the curvature-one ratios

**English** · [简体中文](REPRODUCE.zh-CN.md) · [Arbitrary capacities](general.md) · [Four equal capacities](four-equal.md) · [Capacities (2, 2, 5)](unequal-example.md)

Use Python 3.10 or later. The evaluator enumerates the rational price profiles of the theorem for the prescribed integer capacities. The certificate checker verifies the exact cut inequalities and payments in the two worked examples. Both programs use the standard library. [Evaluator](endpoint-chains.py) · [Exact certificate checker](verify-certificates.py)

```sh
python -B endpoint-chains.py --self-test
python -B endpoint-chains.py 3,3,3,3 3/4
python -B endpoint-chains.py 2,2,5 1/2
python -B verify-certificates.py
```

The two example calls produce $`43/345`$ and $`61/279`$ as the exact worst-case ratios. The evaluator also prints the maximizing profile and its three weights.

An optional numerical check uses NumPy and SciPy to compare the exact coefficient with the original shared-weight linear programs at 88 parameter sets. [Original-program comparison](verify-original-lp.py) · [Serial deadline theorem](../k-bp-fixed-n-directions/serial.md)

```sh
python -B verify-original-lp.py
```
