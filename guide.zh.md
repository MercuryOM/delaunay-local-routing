# 一跳路由的上下界与复算

有限一般位置平面欧氏 Delaunay 图。每跳可读源点、终点、当前点及所有直接邻居的坐标，统一确定性规则，无实例号、点数或预处理标签。$\rho_H$ 可记任意历史，$\rho_0$ 无跨跳状态。衡量全程实走长度与端点直距之比。**全局精确值仍未确定。**

$$
 1.95740960080779475436<R_{12}\le \rho_H\le\rho_0
 \le \frac{296674625453031}{140737488355328}<2.108.
$$

$R_{12}$ 仅为所给 8,192 个固定查询的共同精确值。另有关于一类价格证明的对偶刻画与严格障碍，不提高这里的全局下界。主要上下界已通过内部独立审查，尚未外审。

[中文简报](中文简报.md) · [有限族精确值](真实族下界.md) · [上界算法和几何](三层价格.md) · [连续域核验](三层核验.md) · [有限树与证书对偶](弦状态对偶.md) · [固定终点时的同值定理](固定终点仍有障碍.md) · [七点两图拼接反例](拼接反例.md)

## 复算

从本目录执行。主检查只需 Python 3.10 以上标准库、支持有符号 128 位整数的 GCC 或 Clang。保留 Python 断言。C++ 使用 C++20 语义和普通浮点环境，若编译器缺 OpenMP 可移除 `-fopenmp` 串行重放。大族检查需要数分钟和数 GB 内存。没有网络访问或旧工程依赖。以下文件名与参数应明确给出。

~~~powershell
python -B proof.py real12.json
python -B strict.py
python -B obstruction.py
python -B gap.py
python -B constants.py
$env:TEMP=(Get-Location).Path
$env:TMP=$env:TEMP
g++ -std=c++20 -O3 -Wall -fopenmp fine.cpp -o recheck.exe
if ($LASTEXITCODE -eq 0) { .\recheck.exe bound.dat }
~~~

|入口|数据和验收|
|---|---|
|[proof.py](proof.py) 与 [real12.json](real12.json)|[real12.log](real12.log) 末尾 `PASS`。8,192 图，6,312,850 面，23,941 张表，120,794 键，第 6399 图 23 步，356 个偏离|
|[strict.py](strict.py)|独立从两组坐标点列计算严格小数夹逼，见 [strict.log](strict.log)。不重新解博弈|
|[obstruction.py](obstruction.py) 与 [h12.txt](h12.txt)|[obstruction.log](obstruction.log) 核对 4,096 叶、8,192 次终端比较，只用于价格证明的限制|
|[gap.py](gap.py)|[gap.log](gap.log) 核对两图一般位置、完整空圆面、各次最右关联面与旧点负幂|
|[constants.py](constants.py) 与 [fine.cpp](fine.cpp)|前者在当前目录生成 [constants.inc](constants.inc)。后者验证 [bound.dat](bound.dat)，见 [fine.log](fine.log)，最终 `PASS`，2,568 个初值、10,395,795 个末盒、最大深度 25|

可选运行 `python -B proof.py real11.json`，见 [4,096 图回退清单](real11.json)与[日志](real11.log)。浮点规则演示 [route4.py](route4.py) 的 `next_hop` 只读取本地星，`python -B route4.py` 随机压力测试另需 NumPy 和 SciPy，见 [stress.log](stress.log)。普通浮点压力测试不承担几何或区间证明。[摘要清单](SHA256.txt) 可检查主证据文件是否变化。
