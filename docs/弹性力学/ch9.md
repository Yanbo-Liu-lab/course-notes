## 一、端部条件为什么可以放松：本章的方法论起点

柱形杆扭转与弯曲问题的共同困难在端部：实际构件两端面上外力的分布情况往往并不清楚，工程上只知道其静力效应（合力、合力矩）；即使知道分布，也很难找到一组解答能逐点精确满足端面边界条件。本章的处理办法是：**若杆足够长，则按局部性原理（圣维南原理）放松端面处的边界条件**，即只要求端面应力与给定外载在合力与合力矩上静力等效，而不要求逐点相等。这样得到的解答，在离开端部一定距离的区域内仍然适用，"在一定意义上仍算是精确解"。

**适用前提**：杆要足够长，考察的是远离端部的区段；材料均质、线弹性、各向同性、小变形；端部外载只以静力等效量进入条件。这一放松只对端面有效，**侧面上的边界条件必须逐点满足**——这是本章所有推导中反复出现的不对称安排，也是最容易混淆的一点。

方法上，本章通篇采用**半逆解法**：先根据物理直觉（截面变形的形态、材料力学的已知结果）假设一部分位移或应力的形式，留下一个待定函数，令其满足全部方程与侧面边界条件，最后由端部的静力等效条件定出积分常数（如单位长度扭转角 $\alpha$）。扭转问题的两条求解路线（位移解法与应力解法）都从这套思路入手。

## 二、扭转的位移解法：圣维南扭转函数

### 2.1 这一节解决什么问题

任意横截面形状的等直柱形杆，不计体力，两端受大小相等、转向相反的扭矩 $M$。位移解法要从"截面如何运动"出发，把一个空间问题压缩成横截面 $Oxy$ 平面内的二维边值问题。

### 2.2 位移假设：刚性转动加翘曲

取杆的一端面为 $Oxy$ 平面，$z$ 轴沿杆轴。设 $x$、$y$ 方向的位移与圆柱体扭转时相同：

$$
u=-\alpha yz,\qquad v=\alpha xz\tag{9-1a}
$$

$z$ 方向的位移在圆柱体情形为零（截面保持平面）；非圆截面扭转变形后横截面要发生**翘曲**，故自然地假设

$$
w=\alpha\varphi\left(x,y\right)\tag{9-1b}
$$

其中 $\alpha$ 是单位长度扭转角，$\varphi(x,y)$ 称为**圣维南扭转函数**，反映横截面的翘曲情况。注意 $\varphi$ 只与 $x,y$ 有关——翘曲形状沿杆长不变，这是假设 (9-1) 的一部分，不是推导出来的结论。

### 2.3 方程与边界条件的完整链条

将 (9-1) 代入以位移表示的平衡微分方程（拉梅方程），注意到体积应变 $\theta=0$、$\nabla^{2}u=\nabla^{2}v=0$，前两式自动满足，第三式给出

$$
\nabla^{2}\varphi=\frac{\partial^{2}\varphi}{\partial x^{2}}+\frac{\partial^{2}\varphi}{\partial y^{2}}=0\tag{9-2}
$$

即**扭转函数必须是调和函数**。再由几何方程与物理方程求应力：$\sigma_{x}=\sigma_{y}=\sigma_{z}=\tau_{xy}=0$，而

$$
\tau_{zx}=\alpha G\left(\frac{\partial\varphi}{\partial x}-y\right),\qquad
\tau_{zy}=\alpha G\left(\frac{\partial\varphi}{\partial y}+x\right)\tag{9-3b}
$$

横截面内只剩这两个切应力分量，且与 $z$ 无关——所有横截面上应力分布相同。

**侧面边界条件**：侧面无外力，外法线方向余弦中 $n=0$，前两个条件自动满足，第三个化为

$$
\left(\frac{\partial\varphi}{\partial x}-y\right)l+\left(\frac{\partial\varphi}{\partial y}+x\right)m=0
$$

利用 $\dfrac{\partial\varphi}{\partial x}l+\dfrac{\partial\varphi}{\partial y}m=\dfrac{\mathrm{d}\varphi}{\mathrm{d}\nu}$（$\nu$ 为周界外法线方向，沿用教材记号，与泊松比无关），变为

$$
\frac{\mathrm{d}\varphi}{\mathrm{d}\nu}=yl-xm\qquad\text{（在横截面周界 }s\text{ 上）}\tag{9-4}
$$

**端面条件**：按圣维南放松，要求三个静力量——端面合力为零（两个条件）、合力矩为 $M$（一个条件）。前两个条件（$\iint_{R}\tau_{zx}\,\mathrm{d}x\mathrm{d}y=0$、$\iint_{R}\tau_{zy}\,\mathrm{d}x\mathrm{d}y=0$）在 (9-2)、(9-4) 满足时**恒成立**：用斯托克斯公式把面积分化为沿周界的线积分后，被积函数中恰好出现 (9-4) 的左端，因而逐项为零。剩下的力矩条件给出

$$
M=\alpha G\iint_{R}\left(x^{2}+y^{2}+x\frac{\partial\varphi}{\partial y}-y\frac{\partial\varphi}{\partial x}\right)\mathrm{d}x\mathrm{d}y\tag{9-5}
$$

记

$$
D=\iint_{R}\left(x^{2}+y^{2}+x\frac{\partial\varphi}{\partial y}-y\frac{\partial\varphi}{\partial x}\right)\mathrm{d}x\mathrm{d}y\tag{9-6}
$$

则 $M=\alpha GD$。$GD$ 称为**抗扭刚度**，$D$ 表示截面的几何特性；对圆截面杆，截面无翘曲，$\varphi=0$，$D$ 即极惯性矩 $I_{\mathrm{p}}$。

于是位移解法归结为：**在周界条件 (9-4) 下解调和方程 (9-2) 求 $\varphi$**，再由 (9-1)、(9-3b) 得位移与应力，$\alpha$ 由 $M=\alpha GD$ 确定。这在数学上属于冯·诺伊曼（von Neumann）边值问题，求解比较复杂，故教材随后转向应力解法。

**易错辨析**：式 (9-4) 给定的是 $\varphi$ 沿周界法向的导数（诺伊曼型条件），而不是函数值本身（狄利克雷型）。因此 $\varphi$ 只能确定到相差一个任意常数；这个常数对应杆沿 $z$ 向的刚体平移，对应力毫无影响，因为 (9-3b) 只含 $\varphi$ 的导数。

## 三、扭转的应力解法：普朗特应力函数

### 3.1 这一节解决什么问题

位移解法要解诺伊曼问题，不方便。应力解法换一个入口：直接对应力分量作假设，使平衡方程自动满足，把问题化成一个泊松方程加简单边界条件——这个方程结构正是后面薄膜比拟得以可能的原因。

### 3.2 应力假设与应力函数的引入

假设

$$
\sigma_{x}=\sigma_{y}=\sigma_{z}=\tau_{xy}=0
$$

（与位移解法的结果一致），于是平衡方程只剩三式：$\partial\tau_{zx}/\partial z=0$、$\partial\tau_{zy}/\partial z=0$（说明 $\tau_{zx},\tau_{zy}$ 与 $z$ 无关），以及 $\partial\tau_{zx}/\partial x+\partial\tau_{zy}/\partial y=0$；以应力表示的应变协调方程简化为 $\nabla^{2}\tau_{zx}=0$、$\nabla^{2}\tau_{zy}=0$。

为**自动满足平衡**，引入普朗特（Prandtl）应力函数 $\varPhi(x,y)$：

$$
\tau_{zx}=\alpha G\frac{\partial\varPhi}{\partial y},\qquad
\tau_{zy}=-\alpha G\frac{\partial\varPhi}{\partial x}\tag{9-7}
$$

代入协调方程得 $\partial(\nabla^{2}\varPhi)/\partial x=0$、$\partial(\nabla^{2}\varPhi)/\partial y=0$，故 $\nabla^{2}\varPhi=C$。常数 $C$ 由与位移解法的联系定出：联立 (9-3b) 与 (9-7) 得

$$
\frac{\partial\varPhi}{\partial y}=\frac{\partial\varphi}{\partial x}-y,\qquad
-\frac{\partial\varPhi}{\partial x}=\frac{\partial\varphi}{\partial y}+x
$$

两式分别对 $y$、$x$ 求偏导后相减，并利用 $\nabla^{2}\varphi=0$，得

$$
\nabla^{2}\varPhi=-2\tag{9-8}
$$

**这是泊松方程**，在横截面所组成的区域 $R$ 内成立。推导链条值得记住：$C=-2$ 不是任意规定，而是应力解法与位移解法相互一致（变形协调）的产物。

### 3.3 边界条件：周界上取常数

侧面无面力、$n=0$，第三个边界条件化为 $\tau_{zx}l+\tau_{zy}m=0$。代入 (9-7) 并注意周界上 $l=\dfrac{\mathrm{d}y}{\mathrm{d}s}$、$m=-\dfrac{\mathrm{d}x}{\mathrm{d}s}$，得

$$
\frac{\mathrm{d}\varPhi}{\mathrm{d}s}=\frac{\partial\varPhi}{\partial x}\frac{\mathrm{d}x}{\mathrm{d}s}+\frac{\partial\varPhi}{\partial y}\frac{\mathrm{d}y}{\mathrm{d}s}=0
$$

积分得

$$
\varPhi=k\qquad\text{（在周界 }s\text{ 上）}\tag{9-9}
$$

$k$ 为常数。对**单连通区域**，因应力函数相差一个常数不影响应力，可取 $k=0$：

$$
\varPhi=0\qquad\text{（在周界 }s\text{ 上）}\tag{9-10}
$$

**易错辨析**：式 (9-10) 只对单连通截面成立。多连通截面（厚壁圆筒、闭口薄壁杆）中，外周界可取零，但**内周界上的 $k_{i}$ 不能任取**——它由位移单值条件（等价地，应力环量条件 (9-19)）确定。若在内边界上也强行取 $\varPhi=0$，会丢掉一整族解，圆筒解中 $k_{1}\ne 0$ 就是例证。

### 3.4 扭矩与 D 的表达式（单连通与多连通）

由 $M=\iint_{R}\left(x\tau_{zy}-y\tau_{zx}\right)\mathrm{d}x\mathrm{d}y$，代入 (9-7)，把被积函数改写成散度形式后用斯托克斯公式，并利用 (9-10)，得

$$
M=2\alpha G\iint_{R}\varPhi\,\mathrm{d}x\mathrm{d}y\tag{9-11}
$$

于是

$$
D=2\iint_{R}\varPhi\,\mathrm{d}x\mathrm{d}y\tag{9-12}
$$

即 $D$ 等于应力函数曲面与 $Oxy$ 平面所围体积的两倍。

多连通情形（内边界 $s_{1},\dots,s_{n}$，$\varPhi$ 在其上分别取 $k_{1},\dots,k_{n}$），周界线积分项不再为零，结果为

$$
M=2\alpha G\iint_{R}\varPhi\,\mathrm{d}x\mathrm{d}y+2\alpha G\sum_{i=1}^{n}k_{i}A_{i}\tag{9-13}
$$

$$
D=2\iint_{R}\varPhi\,\mathrm{d}x\mathrm{d}y+2\sum_{i=1}^{n}k_{i}A_{i}\tag{9-14}
$$

其中 $A_{i}$ 为内边界 $s_{i}$ 所围的面积（内边界上的线积分 $\oint_{s_{i}}(xl+ym)\,\mathrm{d}s=-2A_{i}$，负号与内边界法线指向孔洞内部有关）。

应力解法的求解路线：**在 (9-10)（或 (9-9)）下解泊松方程 (9-8) 求 $\varPhi$，由 (9-7) 求应力分量，由 (9-12) 或 (9-14) 求 $D$，再由 $M=\alpha GD$ 定 $\alpha$**。

## 四、两条路线的对偶与抗扭刚度 D

扭转函数 $\varphi$ 与应力函数 $\varPhi$ 由上一节的两组柯西–黎曼型方程联系，是同一个扭转问题在"位移入口"与"应力入口"下的对偶：$\varphi$ 满足拉普拉斯方程 (9-2) 与诺伊曼条件 (9-4)；$\varPhi$ 满足泊松方程 (9-8) 与狄利克雷型条件 (9-10)（多连通时为 (9-9)）。后者在数学上更好处理，也更容易构造近似解与比拟实验，这就是教材以应力解法为主线的理由。

$D$ 的几种表达汇总如下：

| 截面类型 | $D$ 的公式 | 依据 |
| --- | --- | --- |
| 一般截面 | 式 (9-6)，含 $\varphi$ | 位移解法 |
| 单连通截面 | $D=2\iint_R\varPhi\,\mathrm{d}x\mathrm{d}y$ | 式 (9-12) |
| 多连通截面 | 上式再加 $2\sum k_iA_i$ | 式 (9-14) |
| 圆截面 | $\varphi=0$，$D=I_{\mathrm{p}}$ | 式 (9-6) 退化 |

注意 (9-12) 的"体积两倍"解释在多连通情形不完整，必须补上 $2\sum k_{i}A_{i}$，否则 $D$ 会算错（见 §6.3 圆筒一例）。

## 五、薄膜比拟：方程同构与能读出的信息

### 5.1 这一节解决什么问题

即使有了应力函数，多数截面的泊松方程仍无法解析求解。普朗特比拟的价值在于：扭转问题与一块受压薄膜的平衡问题在数学上同构，于是**薄膜的几何形状可以逐点翻译成扭转的力学量**——既能定性勾画应力分布，也能对薄壁截面直接给出工程上足够精确的公式。

### 5.2 同构从哪里来

一块均匀薄膜张在与受扭杆横截面形状相同的水平边界上，受微小均匀压力 $q$，膜内每单位宽度上的张力为 $F_{\mathrm{T}}$。取边长 $\mathrm{d}x$、$\mathrm{d}y$ 的矩形微元，四边张力的 $z$ 向投影与总压力 $q\,\mathrm{d}x\,\mathrm{d}y$ 平衡，略去高阶小量后得垂度 $Z(x,y)$ 满足的方程

$$
\nabla^{2}Z=\frac{\partial^{2}Z}{\partial x^{2}}+\frac{\partial^{2}Z}{\partial y^{2}}=-\frac{q}{F_{\mathrm{T}}}\tag{9-15}
$$

而垂度在边界上显然为零：

$$
Z=0\qquad\text{（在周界 }s\text{ 上）}\tag{9-16}
$$

(9-15)、(9-16) 与 (9-8)、(9-10) 完全同构（同为泊松方程加零边界值）。令数量上 $Z=\alpha G\varPhi$，代入 (9-15) 并与 (9-8) 比较，得两套物理参数之间的换算关系

$$
F_{\mathrm{T}}=\frac{q}{2\alpha G}
$$

同时 $2\iint_{R}Z\,\mathrm{d}x\mathrm{d}y=\alpha GD\cdot$（数量上）$=M$，即只要适当调整薄膜的高度使 $2V=M$（$V$ 为薄膜与边界平面间的体积），薄膜垂度就逐点代表 $\alpha G\varPhi$。

### 5.3 从薄膜形状读出什么

**（1）切应力线。** 用一系列与 $Oxy$ 平面平行的平面截薄膜曲面，得等高线 $Z=\text{const}$。等高线上垂度沿切向的变化率为零，即 $\partial Z/\partial s=0$，对应 $\partial\varPhi/\partial s=0$。把 (9-7) 中的 $x,y$ 换成曲线坐标 $\nu,s$，得切应力沿等高线法向、切向的分量：

$$
\tau_{\nu}=\alpha G\frac{\partial\varPhi}{\partial s}=0,\qquad
\tau_{s}=-\alpha G\frac{\partial\varPhi}{\partial\nu}\tag{9-18}
$$

（这里的 $\nu$ 仍是法线方向记号。）即**横截面上任一点的切应力总是沿着过薄膜上对应点的等高线的切线方向**，其值为 $\tau_{s}=-\alpha G\,\partial\varPhi/\partial\nu$。等高线在横截面上的对应曲线称为**切应力线**。由此立得两条重要推论：

- 横截面周界是一条切应力线（周界上 $\varPhi$ 为常数）；
- **最大切应力一定发生在横截面的周界上**——要知道哪一点切应力最大，就看薄膜上哪一点斜率最大。

**（2）应力环量。** 取任一条等高线 $\bar s$，考虑其所围部分薄膜（面积 $A$）的平衡：

$$
-\oint_{\bar{s}}F_{\mathrm{T}}\frac{\partial Z}{\partial\nu}\,\mathrm{d}s=qA
$$

代入 $F_{\mathrm{T}}=q/(2\alpha G)$ 与 $\partial Z/\partial\nu=\alpha G\,\partial\varPhi/\partial\nu=-\tau_{s}$，得

$$
\oint_{\bar{s}}\tau_{s}\,\mathrm{d}s=2\alpha GA\tag{9-19}
$$

左边的积分称为**应力环量**。它是 §9-8 推导闭口薄壁杆单位长度扭转角公式的核心工具。

**适用前提**：薄膜垂度必须微小（小挠度，斜率的平方可略）；比拟给出的是数学同构，薄膜参数与扭转参数的对应靠 $F_{\mathrm{T}}=q/(2\alpha G)$ 与 $2V=M$ 两个约定建立。原文也指出，很难完全通过薄膜比拟测定应力分布，它主要用于定性勾画横截面上应力分布的大致情况，以及推导薄壁杆的近似公式。

## 六、典型截面的扭转解

### 6.1 椭圆截面杆：精确解的全过程

周界方程为 $\dfrac{x^{2}}{a^{2}}+\dfrac{y^{2}}{b^{2}}-1=0$，$a,b$ 为半轴。按"周界上 $\varPhi=0$"反推，取

$$
\varPhi=B\left(\frac{x^{2}}{a^{2}}+\frac{y^{2}}{b^{2}}-1\right)
$$

则边界条件 (9-10) 自动满足。代入方程 (9-8) 定出 $B=-\dfrac{a^{2}b^{2}}{a^{2}+b^{2}}$。再由 (9-7) 得应力分量 $\tau_{zx}=-\dfrac{2a^{2}}{a^{2}+b^{2}}\alpha Gy$、$\tau_{zy}=\dfrac{2b^{2}}{a^{2}+b^{2}}\alpha Gx$。把 $\varPhi$ 代入 (9-12)，利用 $\iint_{R}x^{2}\mathrm{d}x\mathrm{d}y=\dfrac{\pi a^{3}b}{4}$、$\iint_{R}y^{2}\mathrm{d}x\mathrm{d}y=\dfrac{\pi ab^{3}}{4}$、$\iint_{R}\mathrm{d}x\mathrm{d}y=\pi ab$，得

$$
D=\frac{\pi a^{3}b^{3}}{a^{2}+b^{2}},\qquad
\alpha=\frac{M}{GD}=\frac{a^{2}+b^{2}}{\pi Ga^{3}b^{3}}M
$$

代回应力表达式，最终

$$
\tau_{zx}=-\frac{2M}{\pi ab^{3}}y,\qquad
\tau_{zy}=\frac{2M}{\pi a^{3}b}x\tag{9-20}
$$

横截面上任一点的合成切应力为 $\tau=\dfrac{2M}{\pi ab}\sqrt{\dfrac{x^{2}}{a^{4}}+\dfrac{y^{2}}{b^{4}}}$。由薄膜比拟（最大切应力在周界上，看薄膜斜率最大处），最大切应力发生在**短轴两端** $(x=0,\,y=\pm b)$：

$$
\tau_{\max}=\frac{2M}{\pi ab^{2}}
$$

最小切应力在长轴两端 $(x=\pm a,\,y=0)$，值为 $\dfrac{2M}{\pi a^{2}b}$。

**翘曲**：把应力分量与 (9-3b) 联立，积分得 $\varphi=-\dfrac{a^{2}-b^{2}}{a^{2}+b^{2}}xy$（积分中出现的 $f_{1}(y)=f_{2}(x)$ 只对应截面沿 $z$ 向的刚体平移 $w_{0}$，略去），故

$$
w=\alpha\varphi=-\alpha\frac{a^{2}-b^{2}}{a^{2}+b^{2}}xy
=-\frac{a^{2}-b^{2}}{\pi Ga^{3}b^{3}}Mxy\tag{9-21}
$$

横截面变形后成为双曲抛物面。$a=b$ 时 $w\equiv 0$，退化为圆截面的平面假设；只要长短轴不等，翘曲就不为零。

### 6.2 带半圆槽的圆轴：应力集中

圆轴半径 $a$，槽半径 $b$。在以原点为极点的极坐标中，圆槽方程 $f_{1}(\rho,\varphi)=\rho^{2}-b^{2}=0$，圆轴方程 $f_{2}(\rho,\varphi)=\rho-2a\cos\varphi=0$。两个边界上 $\varPhi$ 都应为常数，故设

$$
\varPhi=B\frac{f_{1}f_{2}}{\rho}
=B\left(\rho^{2}-b^{2}-2a\rho\cos\varphi+\frac{2ab^{2}}{\rho}\cos\varphi\right)
$$

代入极坐标形式的泊松方程

$$
\nabla^{2}\varPhi=\frac{\partial^{2}\varPhi}{\partial\rho^{2}}
+\frac{1}{\rho}\frac{\partial\varPhi}{\partial\rho}
+\frac{1}{\rho^{2}}\frac{\partial^{2}\varPhi}{\partial\varphi^{2}}=-2
$$

得 $B=-\dfrac{1}{2}$，于是 $\varPhi=\dfrac{1}{2}\left(b^{2}-\rho^{2}+2a\rho\cos\varphi-\dfrac{2ab^{2}}{\rho}\cos\varphi\right)$，应力分量为

$$
\tau_{z\varphi}=-\alpha Ga\left(1-\frac{b^{2}}{\rho^{2}}\right)\sin\varphi
$$

$$
\tau_{z\rho}=\alpha G\left[\rho-a\left(1+\frac{b^{2}}{\rho^{2}}\right)\cos\varphi\right]\tag{9-22}
$$

最大切应力发生在**槽底** $\rho=b,\ \varphi=0$ 处，值为

$$
\tau_{\max}=\alpha G\left(2a-b\right)
$$

当 $b$ 远小于 $a$ 时，$\tau_{\max}\approx 2\alpha Ga$，即**无槽圆轴（半径 $a$）最大切应力 $\alpha Ga$ 的 2 倍**。这是本章第一个应力集中实例：凹槽底部切应力显著抬高。注意"2 倍"这一结论依赖 $b\ll a$ 与半圆槽这两个条件，不能当作普适的集中系数。

### 6.3 厚壁圆筒的扭转：多连通截面的标准例子

内半径 $a$、外半径 $b$ 的圆筒。设 $\varPhi=B(\rho^{2}-b^{2})$：外边界上 $\varPhi=0$，内边界上 $(\varPhi)_{\rho=a}=B(a^{2}-b^{2})$，**不为零**。代入极坐标泊松方程得 $B=-\dfrac{1}{2}$，即 $\varPhi=-\dfrac{1}{2}(\rho^{2}-b^{2})$，应力为 $\tau_{z\varphi}=\alpha G\rho$、$\tau_{z\rho}=0$。

求 $D$ 必须用多连通公式 (9-14)：$n=1$、$k_{1}=-\dfrac{1}{2}(a^{2}-b^{2})$、$A_{1}=\pi a^{2}$，面积分化为极坐标后得

$$
D=2\int_{0}^{2\pi}\!\left[\int_{a}^{b}\varPhi\rho\,\mathrm{d}\rho\right]\mathrm{d}\varphi+2k_{1}A_{1}
=\frac{\pi}{2}\left(b^{4}-a^{4}\right)
$$

而 $\alpha=\dfrac{M}{GD}=\dfrac{2M}{\pi G\left(b^{4}-a^{4}\right)}$。代回得

$$
\tau_{z\rho}=0,\qquad
\tau_{z\varphi}=\frac{2M\rho}{\pi\left(b^{4}-a^{4}\right)}\tag{9-23}
$$

$$
\tau_{zx}=-\frac{2My}{\pi\left(b^{4}-a^{4}\right)},\qquad
\tau_{zy}=\frac{2Mx}{\pi\left(b^{4}-a^{4}\right)}\tag{9-24}
$$

最大切应力在外边界 $\rho=b$ 处，$\tau_{\max}=\dfrac{2Mb}{\pi\left(b^{4}-a^{4}\right)}$。

**易错辨析**：此题若误用单连通公式 (9-12) 而丢掉 $2k_{1}A_{1}$ 项，$D$ 就会算错。圆筒与实心圆轴的应力分布形状相同（都是 $\tau\propto\rho$），差别在应力函数在内边界上取非零常数，这部分对 $D$ 的贡献不能省略。多连通截面的未知量比单连通多一组 $k_{i}$，须由位移单值条件（等价地，应力环量条件）补足方程数。

### 6.4 矩形截面杆：级数解与狭矩形近似

矩形边长 $a\times b$。先看**狭长矩形**（$a/b$ 很大）：由薄膜比拟，薄膜中部几乎不受短边约束、接近柱面，故 $\varPhi$ 几乎与 $x$ 无关，近似取 $\varPhi=\varPhi(y)$。方程 (9-8) 退化为常微分方程 $\mathrm{d}^{2}\varPhi/\mathrm{d}y^{2}=-2$，边界条件 $\varPhi\left(\pm\dfrac{b}{2}\right)=0$，解得

$$
\varPhi=-\left(y^{2}-\frac{b^{2}}{4}\right)\tag{9-25}
$$

于是

$$
D=2\iint_{R}\varPhi\,\mathrm{d}x\mathrm{d}y=\frac{ab^{3}}{3},\qquad
\alpha=\frac{M}{GD}=\frac{3M}{Gab^{3}}\tag{9-26}
$$

$$
\tau_{zx}=\alpha G\frac{\partial\varPhi}{\partial y}=-\frac{6M}{ab^{3}}y,\qquad
\tau_{zy}=0\tag{9-27}
$$

这个应力表达式除短边附近外对截面大部分区域正确。最大切应力发生在**长边中点** $y=\pm\dfrac{b}{2}$ 处：

$$
\tau_{\max}=\frac{3M}{ab^{2}}\tag{9-28}
$$

**任意边长比**的矩形：以狭矩形解为基础加修正项，取 $\varPhi=\dfrac{b^{2}}{4}-y^{2}+\varPhi_{1}(x,y)$。$\varPhi$ 须满足 (9-8)，故修正函数满足拉普拉斯方程；边界条件要求 $\varPhi\left(\pm\dfrac{a}{2},y\right)=0$、$\varPhi\left(x,\pm\dfrac{b}{2}\right)=0$，于是 $\varPhi_{1}$ 在短边上满足 $\varPhi_{1}\left(x,\pm\dfrac{b}{2}\right)=0$，在长边上满足 $\varPhi_{1}\left(\pm\dfrac{a}{2},y\right)=y^{2}-\dfrac{b^{2}}{4}$。分离变量 $\varPhi_{1}=X(x)Y(y)$ 得 $X''-\lambda^{2}X=0$、$Y''+\lambda^{2}Y=0$；由薄膜比拟知解对 $x$、$y$ 都应对称，取 $\varPhi_{1}=A\cosh\lambda x\cos\lambda y$。短边条件给出 $\lambda_{n}=\dfrac{(2n+1)\pi}{b}$，作级数

$$
\varPhi_{1}=\sum_{n=0}^{\infty}A_{n}\cosh\frac{(2n+1)\pi x}{b}\cos\frac{(2n+1)\pi y}{b}
$$

再由长边条件，把 $y^{2}-\dfrac{b^{2}}{4}$ 按上述余弦函数展开（两边乘 $\cos\dfrac{(2m+1)\pi y}{b}$ 后积分，用三角函数正交性），得

$$
A_{n}=\frac{(-1)^{n+1}8b^{2}}{\pi^{3}(2n+1)^{3}\cosh\dfrac{(2n+1)\pi a}{2b}}
$$

代回得应力函数

$$
\varPhi=\frac{8b^{2}}{\pi^{3}}\sum_{n=0}^{\infty}
\frac{(-1)^{n+1}\cosh\dfrac{(2n+1)\pi x}{b}\cos\dfrac{(2n+1)\pi y}{b}}
{(2n+1)^{3}\cosh\dfrac{(2n+1)\pi a}{2b}}
+\frac{b^{2}}{4}-y^{2}\tag{9-29}
$$

由 (9-12) 积分得

$$
D=ab^{3}\left[\frac{1}{3}-\frac{64}{\pi^{5}}\frac{b}{a}
\sum_{n=0}^{\infty}\frac{\tanh\dfrac{(2n+1)\pi a}{2b}}{(2n+1)^{5}}\right]
$$

工程上把结果写成参数形式

$$
\alpha=\frac{M}{ab^{3}G\beta},\qquad
\tau_{\max}=\frac{M}{ab^{2}\gamma}\tag{9-30, 9-31}
$$

因子 $\beta$、$\gamma$ 只与比值 $a/b$ 有关：

| $a/b$ | $\beta$ | $\gamma$ |
| --- | --- | --- |
| 1.0 | 0.141 | 0.208 |
| 3.0 | 0.263 | 0.267 |
| 10.0 | 0.312 | 0.312 |
| 很大 | 0.333 | 0.333 |

当 $a/b$ 很大时 $\beta,\gamma\to\dfrac{1}{3}$，(9-30)、(9-31) 分别退化为狭矩形公式 (9-26)、(9-28)。由薄膜比拟可以断定：任意边长比的矩形截面，最大切应力都发生在**长边中点**处。

**适用前提**：狭矩形近似 (9-25)–(9-28) 只在 $a/b\gg1$ 且远离短边的区域有效；短边附近的分布须由级数解描述。

## 七、薄壁杆的扭转：开口与闭口

### 7.1 开口薄壁杆

工程上常用的开口薄壁杆（角钢、工字钢、槽钢等），横截面大多由等宽度的狭长矩形组成。由薄膜比拟可以想象：一个直的狭长矩形和一个曲的狭长矩形，若长度同为 $a$、宽度同为 $b$，则张在其上的薄膜在相同的 $q$ 与 $F_{\mathrm{T}}$ 下，体积与斜率大体相同。因此**曲的狭长矩形截面扭杆，可用同材料、同长同宽的直矩形截面杆代替**，而不致引起多大误差——这是开口薄壁杆全部计算的基础。

设第 $i$ 个狭长矩形长 $a_{i}$、宽 $b_{i}$，承受扭矩 $M_{i}$，$\tau_{i}$ 为该矩形长边中点附近的切应力。整根杆各部分有**相同的单位长度扭转角** $\alpha$（变形协调），对每一块用狭矩形公式 (9-26)、(9-28)：

$$
\alpha=\frac{3M_{i}}{Ga_{i}b_{i}^{3}},\qquad
\tau_{i}=\frac{3M_{i}}{a_{i}b_{i}^{2}}
$$

由第一式得 $M_{i}=\dfrac{G\alpha a_{i}b_{i}^{3}}{3}$，整个截面 $M=\sum M_{i}=\dfrac{G\alpha}{3}\sum a_{i}b_{i}^{3}$，消去 $M_{i}$ 后得

$$
\alpha=\frac{3M}{G\sum a_{i}b_{i}^{3}}\tag{9-32}
$$

$$
\tau_{i}=\frac{3Mb_{i}}{\sum a_{i}b_{i}^{3}}\tag{9-33}
$$

式 (9-33) 对各狭长矩形**长边中点**的切应力给出相当精确的值。但要注意：在两个狭长矩形的联结处（内圆角）可能发生远大于此的**局部切应力**；原文给出的是 $\tau_{\max}/\tau_{i}$ 随内圆角曲率半径 $\rho$ 与宽度 $b_{i}$ 之比变化的大体关系（曲线，非解析式），内圆角越尖，局部应力越高。

### 7.2 闭口薄壁杆与剪流

闭口薄壁杆（箱形、管形截面）同样用薄膜比拟求近似解。假想在横截面**外边界**上张一个薄膜（垂度为零），再用粘在薄膜上的**无重不变形平板**把孔洞盖住，这样薄膜在内边界处的垂度为常量 $h$。由于杆壁厚度 $\delta$ 很小，沿厚度方向薄膜的斜率可视为常量，于是壁厚为 $\delta$ 处切应力的大小等于薄膜的斜率：

$$
\tau=\frac{h}{\delta}
$$

扭矩等于 $Oxy$ 平面与薄膜之间体积的两倍。设截面中线所包围的面积（内外边界所围面积的平均值）为 $A$，则 $M=2Ah$，即 $h=\dfrac{M}{2A}$，代入得

$$
\tau=\frac{M}{2A\delta}\tag{9-34}
$$

**剪流**：由 (9-34)，乘积 $\tau\delta=\dfrac{M}{2A}$ 沿截面中线为常量——切应力与壁厚成反比，最大切应力发生在杆壁**最薄**处。$\tau\delta$ 沿周线不变这一事实就是闭口薄壁杆的剪流概念，它使 (9-34) 可以逐点用于变壁厚截面。

求单位长度扭转角 $\alpha$ 用应力环量公式 (9-19)——截面中线是等高线（其上 $\varPhi$ 为常数），故

$$
\oint_{s}\tau\,\mathrm{d}s=\frac{M}{2A}\oint_{s}\frac{\mathrm{d}s}{\delta}=2G\alpha A
$$

由此得

$$
\alpha=\frac{M}{4A^{2}G}\oint_{s}\frac{\mathrm{d}s}{\delta}\tag{9-35}
$$

杆壁等厚时 $\alpha=\dfrac{Ml}{4A^{2}G\delta}$，$l$ 为中线长度。若闭口薄壁杆有凹角，凹角处可能发生高度的应力集中，原文同样以 $\tau_{\max}/\tau$ 对 $\rho/\delta$ 的关系曲线给出大体趋势，未给解析式。

**两孔闭口截面**（横截面有两个孔的多连通域）：壁厚 $\delta_{1},\delta_{2},\delta_{3}$，薄膜内边界高度 $h_{1},h_{2}$，则

$$
\tau_{1}=\frac{h_{1}}{\delta_{1}},\qquad
\tau_{2}=\frac{h_{2}}{\delta_{2}},\qquad
\tau_{3}=\frac{h_{1}-h_{2}}{\delta_{3}}=\frac{\tau_{1}\delta_{1}-\tau_{2}\delta_{2}}{\delta_{3}}
$$

由薄膜与外边界平面间的体积得扭矩 $M=2A_{1}\delta_{1}\tau_{1}+2A_{2}\delta_{2}\tau_{2}$（$A_{1},A_{2}$ 为两条中心闭合线所围面积）；再分别对两条中心闭合线用 (9-19) 列应力环量方程（等厚时为 $\tau_{1}l_{1}+\tau_{3}l_{3}=2G\alpha A_{1}$、$\tau_{2}l_{2}-\tau_{3}l_{3}=2G\alpha A_{2}$，$l_{1},l_{2},l_{3}$ 为各段中线长度），与扭矩方程、$\tau_{3}$ 的关系式联立，即解出 $\tau_{1},\tau_{2},\tau_{3}$ 与 $\alpha$（教材式 (9-36)、(9-37)；原文此处排印受损，但解题结构就是"总扭矩方程 + 每孔一个环量方程"）。孔更多时方法完全相同。

### 7.3 为什么闭口的抗扭刚度远大于开口

把同一中线、同一壁厚的闭口与开口杆直接对比。由 (9-35)，等厚闭口的 $GD=\dfrac{4A^{2}\delta}{l}$，即 $D_{\text{闭}}\propto A^{2}\delta$；而把同样中线拉直成狭矩形（长 $l$ 宽 $\delta$）的开口杆，由 (9-32) 的单块形式 $D_{\text{开}}=\dfrac{1}{3}l\delta^{3}$，$D\propto\delta^{3}$。两者之比

$$
\frac{D_{\text{闭}}}{D_{\text{开}}}=\frac{12A^{2}}{l^{2}\delta^{2}}
$$

薄壁时 $A$ 是 $\delta$ 量级的截面包围面积的平方量级，这个比值远大于 1。物理图像在薄膜比拟里一目了然：闭口截面允许薄膜被平板整体抬起一个高度 $h$，膜下体积大而斜率小；开口截面薄膜必须从边界线直接张起，只能形成一条窄脊，斜率大。同样的扭矩下，闭口杆的扭转角小得多、切应力也小得多——这就是箱形截面构件抗扭性能好的原因，也是工程上"闭口截面优于开口截面"的弹性力学依据。

**适用前提**：(9-34)、(9-35) 是薄壁（$\delta$ 相对截面总体尺寸很小）、闭口、沿厚度斜率近似均匀、线弹性下的近似结果；开口公式 (9-32)、(9-33) 要求各组成矩形足够狭长，且联结处局部应力须另行校核；变壁厚或凹角处的应力集中都不在这两个公式的描述范围内。

## 八、柱形杆的弯曲：弯曲应力函数

### 8.1 这一节解决什么问题

悬臂柱形杆在自由端面上受切向集中力 $F$（与 $x$ 轴平行）作用而产生横向弯曲，杆长 $L$。坐标原点取在固定端面的形心，$z$ 轴沿杆轴，$x$、$y$ 轴与截面的**形心主轴**重合。$F$ 作用线的位置不是任意的：应根据"杆没有扭转而只有弯曲"的条件来决定（原文以脚注说明，本章未展开弯曲中心的计算）。要求的是横截面上的切应力分布——这正是材料力学剪切应力公式（如 $\tau=\dfrac{FS^{*}}{I_{y}b}$ 型的抛物线假设）给出不了精确形态、也回答不了 $\tau_{zy}$ 是否为零的地方。

### 8.2 半逆假设与简化后的方程

用应力解法，作半逆假设：轴向正应力同材料力学的结果一样，纵向纤维之间无挤压，即

$$
\sigma_{z}=\frac{M_{y}}{I_{y}}x=-\frac{F}{I_{y}}\left(L-z\right)x,\qquad
\sigma_{x}=\sigma_{y}=\tau_{xy}=0\tag{9-38}
$$

其余分量 $\tau_{zx},\tau_{zy}$ 待求。将 (9-38) 代入平衡微分方程与以应力表示的应变协调方程，并略去体力，两组方程简化为

$$
\frac{\partial\tau_{zx}}{\partial z}=0,\qquad
\frac{\partial\tau_{zy}}{\partial z}=0,\qquad
\frac{\partial\tau_{zx}}{\partial x}+\frac{\partial\tau_{zy}}{\partial y}=-\frac{F}{I_{y}}x
$$

$$
\nabla^{2}\tau_{zy}=0,\qquad
\nabla^{2}\tau_{zx}=-\frac{F}{\left(1+\nu\right)I_{y}}
$$

前两式说明 $\tau_{zx},\tau_{zy}$ 只是 $x,y$ 的函数。第三式是含"源项"的平衡方程——比扭转的对应方程多出右端 $-\dfrac{F}{I_{y}}x$，这是弯曲与扭转在方程层面的第一个差别。协调方程中 $\nabla^{2}\tau_{zx}$ 的右端出现因子 $\dfrac{1}{1+\nu}$：弯曲切应力分布**与泊松比有关**，而扭转应力分布与弹性常数无关——这是第二个差别，也是后面椭圆杆两种极限差异的根源。

### 8.3 弯曲应力函数与 f(y) 的选择自由度

为自动满足含源项的平衡方程，引入弯曲应力函数 $\varPhi(x,y)$：

$$
\tau_{zx}=\frac{\partial\varPhi}{\partial y}-\frac{F}{2I_{y}}x^{2}+f\left(y\right),\qquad
\tau_{zy}=-\frac{\partial\varPhi}{\partial x}\tag{9-39}
$$

其中 $f(y)$ 是**任意函数**。注意构造逻辑：$-\dfrac{F}{2I_{y}}x^{2}$ 项使 $\partial\tau_{zx}/\partial x$ 恰好给出平衡方程的右端，剩下的 $f(y)$ 因与 $x$ 无关而不破坏平衡——它的存在正是为了下文把边界条件化简。

把 (9-39) 代入协调方程，得

$$
\nabla^{2}\varPhi=\frac{\nu}{1+\nu}\frac{F}{I_{y}}y-f'\left(y\right)+k
$$

其中 $k$ 为积分常数。**$k$ 可证明为零**，这段论证是本章最精彩的"物理翻译"之一：考虑横截面单元的转动 $\omega_{z}=2r=\dfrac{\partial v}{\partial x}-\dfrac{\partial u}{\partial y}$，交换求导次序可把 $r$ 沿 $z$ 的变化率化为切应力的组合

$$
\frac{\partial r}{\partial z}
=\frac{1}{2G}\left(\frac{\partial\tau_{zy}}{\partial x}-\frac{\partial\tau_{zx}}{\partial y}\right)
$$

将 (9-39) 代入并利用上述方程，得

$$
-\frac{\partial r}{\partial z}=\frac{\nu}{E}\frac{Fy}{I_{y}}+\frac{k}{2G}
$$

设想把杆分割成无数根纵向微条：$y$ 的一次项使不同 $y$ 坐标的微条产生不同的单位长度转角，引起**横截面畸变**；常数项 $k/2G$ 使所有微条产生相同的单位长度轴向转角——它代表**扭转变形**，$\alpha=k/2G$ 正是单位长度扭转角。按题设条件杆不产生扭转，故 $\alpha=0$，即 $k=0$。最终方程为

$$
\nabla^{2}\varPhi=\frac{\nu}{1+\nu}\frac{F}{I_{y}}y-f'\left(y\right)\tag{9-40}
$$

仍是泊松方程，右端由 $f$ 的选择决定。

**侧面边界条件与 $f(y)$ 的选择**。杆侧面无外力、$n=0$，把 (9-38)、(9-39) 代入应力边界条件，并注意周界上 $l=\dfrac{\mathrm{d}y}{\mathrm{d}s}$、$m=-\dfrac{\mathrm{d}x}{\mathrm{d}s}$，整理得

$$
\frac{\mathrm{d}\varPhi}{\mathrm{d}s}
=\left[\frac{Fx^{2}}{2I_{y}}-f\left(y\right)\right]\frac{\mathrm{d}y}{\mathrm{d}s}
\qquad\text{（在周界 }s\text{ 上）}
$$

分两段讨论：

- 在**垂直于 $y$ 轴**的周边上 $\dfrac{\mathrm{d}y}{\mathrm{d}s}=0$，于是 $\dfrac{\mathrm{d}\varPhi}{\mathrm{d}s}=0$，$\varPhi$ 在这段周边上为常数；
- 在**不垂直于 $y$ 轴**的周边上（设上下边界对称于 $y$ 轴），**选择** $f(y)$ 使

$$
\frac{F}{2I_{y}}x^{2}-f\left(y\right)=0
\qquad\text{（在周界 }s\text{ 上）}\tag{9-41}
$$

即把周界方程写成 $x^{2}=x^{2}(y)$ 后，取 $f(y)=\left[\dfrac{Fx^{2}}{2I_{y}}\right]_{s}$。这样该段周边上也有 $\dfrac{\mathrm{d}\varPhi}{\mathrm{d}s}=0$。

两段合起来，$\varPhi$ 的边界值处处为常数；又因应力函数相差一个常数不影响应力，总可以把它取为零：

$$
\varPhi=0\qquad\text{（在周界 }s\text{ 上）}\tag{9-42}
$$

**这就是 $f(y)$ 的作用与选择自由度的来源**：$f(y)$ 不是物理量，对任意 $f(y)$，真实的应力分布相同——它只是 (9-39) 中 $\tau_{zx}$ 的一个可调成分。选择它的唯一目的是把边界条件统一化成最简的齐次形式 (9-42)，同时把方程 (9-40) 的右端变成已知函数。$f$ 的具体取法完全由截面的周界形状决定（椭圆给二次函数、矩形上下边给常数，见下两小节）。要注意 (9-41) 的写法默认了周界可表成 $x^{2}$ 为 $y$ 的单值函数——**上下边界关于 $y$ 轴对称**是这一处理的前提，教材的两个算例都满足它。

**端面条件的验证**。自由端只知外力静力等效于剪力 $F$，按圣维南原理写成 $\iint_{R}\tau_{zx}\,\mathrm{d}x\mathrm{d}y=F$、$\iint_{R}\tau_{zy}\,\mathrm{d}x\mathrm{d}y=0$。可以验证二者**自动满足**：第二个积分化为 $-\oint_{s}\varPhi l\,\mathrm{d}s=0$（用 (9-42)）；第一个积分中，$\iint_{R}\dfrac{\partial\varPhi}{\partial y}\mathrm{d}x\mathrm{d}y=\oint_{s}\varPhi m\,\mathrm{d}s=0$，$-\dfrac{F}{2I_{y}}\iint_{R}x^{2}\mathrm{d}x\mathrm{d}y=-\dfrac{F}{2}$（用 $\iint_{R}x^{2}\mathrm{d}x\mathrm{d}y=I_{y}$），而 $\iint_{R}f\,\mathrm{d}x\mathrm{d}y=\oint_{s}xf\,\mathrm{d}y$ 再代入 (9-41) 化为 $\dfrac{3F}{2}$，合计 $-\dfrac{F}{2}+\dfrac{3F}{2}=F$。于是弯曲问题完整归结为：**按 (9-41) 选 $f(y)$，在 (9-42) 下解泊松方程 (9-40)**，求出 $\varPhi$ 后由 (9-39) 得应力。方程 (9-40) 同样可以借助薄膜比拟法求解。

### 8.4 椭圆截面杆的弯曲

长短半轴分别为 $a$（沿 $x$）和 $b$（沿 $y$）的椭圆截面，椭圆的中心即为弯曲中心。周界上 $x^{2}=a^{2}-\dfrac{a^{2}}{b^{2}}y^{2}$，代入 (9-41) 得

$$
f\left(y\right)=\left[\frac{F}{2I_{y}}x^{2}\right]_{s}
=\frac{F}{2I_{y}}\left(a^{2}-\frac{a^{2}}{b^{2}}y^{2}\right)
$$

——一个二次函数。代入 (9-40) 得

$$
\nabla^{2}\varPhi=\frac{F}{I_{y}}\left(\frac{a^{2}}{b^{2}}+\frac{\nu}{1+\nu}\right)y
$$

按"周界上 $\varPhi=0$"反推，试取

$$
\varPhi=B\left(\frac{x^{2}}{a^{2}}+\frac{y^{2}}{b^{2}}-1\right)y
$$

它显然满足 (9-42)。代入方程，比较两边 $y$ 的系数，得

$$
B=\frac{\left(1+\nu\right)a^{2}+\nu b^{2}}{2\left(1+\nu\right)\left(3a^{2}+b^{2}\right)}\frac{Fa^{2}}{I_{y}}
$$

代回并由 (9-39) 求应力分量，结果为

$$
\tau_{zx}=\frac{2\left(1+\nu\right)a^{2}+b^{2}}{2\left(1+\nu\right)\left(3a^{2}+b^{2}\right)}\frac{F}{I_{y}}
\left[a^{2}-x^{2}-\frac{\left(1-2\nu\right)a^{2}}{2\left(1+\nu\right)a^{2}+b^{2}}y^{2}\right]\tag{9-43}
$$

$$
\tau_{zy}=-\frac{\left(1+\nu\right)a^{2}+\nu b^{2}}{\left(1+\nu\right)\left(3a^{2}+b^{2}\right)}\frac{F}{I_{y}}xy
$$

两个与初等理论不同的特征立刻可见：$\tau_{zx}$ 中出现了 $y^{2}$ 项（初等理论沿 $y$ 方向是均匀的抛物线）；$\tau_{zy}$ 不为零（初等理论完全忽略它）。

在横轴上（$x=0$）$\tau_{zy}=0$，而

$$
\left(\tau_{zx}\right)_{x=0}=\frac{\left(1+\nu\right)a^{2}+\dfrac{b^{2}}{2}}{\left(1+\nu\right)\left(3a^{2}+b^{2}\right)}\frac{Fa^{2}}{I_{y}}
\left[1-\frac{\left(1-2\nu\right)y^{2}}{2\left(1+\nu\right)a^{2}+b^{2}}\right]\tag{9-44}
$$

**最大切应力发生在椭圆的中心**（形心处）：

$$
\tau_{\max}=\frac{\left(1+\nu\right)a^{2}+\dfrac{1}{2}b^{2}}{\left(1+\nu\right)\left(3a^{2}+b^{2}\right)}\frac{Fa^{2}}{I_{y}}\tag{9-45}
$$

这与扭转问题"最大切应力在周界上"形成鲜明对照。原因在应力函数的结构：扭转时 $\varPhi$ 从周界零值向内单调隆起，斜率最大处在边界；弯曲时 (9-39) 在 $\partial\varPhi/\partial y$ 之外还叠加了 $-\dfrac{F}{2I_{y}}x^{2}+f(y)$ 这一主要项，合成分布在中心取最大。

**两种极限**（前提：线弹性、端部静力等效加载、离开端部考察）：

- $b\ll a$（狭长椭圆，长轴沿弯曲平面）：略去 $b^{2}/a^{2}$ 项，得

    $$
    \tau_{\max}=\frac{4}{3}\frac{F}{\pi ab}\tag{9-46}
    $$

    与初等理论的结果相同。
- $b\gg a$：略去 $a^{2}/b^{2}$ 项，得

    $$
    \tau_{\max}=\frac{2}{1+\nu}\frac{F}{\pi ab}\tag{9-47}
    $$

    而水平轴两端 $\left(\tau_{zx}\right)_{y=\pm b}=\dfrac{4\nu}{1+\nu}\dfrac{F}{\pi ab}$（式 (9-48)）。此时切应力沿水平轴的分布远非均匀，且与 $\nu$ 的大小有关：取 $\nu=0.3$，则 $\tau_{\max}=1.54\dfrac{F}{\pi ab}$、端点为 $0.92\dfrac{F}{\pi ab}$，最大切应力比初等理论结果约大 **14%**。

**圆截面**（在 (9-44) 中令 $a=b$）：

$$
\left(\tau_{zx}\right)_{x=0}=\frac{3+2\nu}{8\left(1+\nu\right)}\frac{Fa^{2}}{I_{y}}
\left(1-\frac{1-2\nu}{3+2\nu}\frac{y^{2}}{a^{2}}\right)\tag{9-49}
$$

最大切应力在圆心处：

$$
\tau_{\max}=\frac{3+2\nu}{2\left(1+\nu\right)}\frac{F}{\pi a^{2}}\tag{9-50}
$$

水平直径两端为 $\dfrac{1+2\nu}{1+\nu}\dfrac{F}{\pi a^{2}}$（式 (9-51)）。取 $\nu=0.3$，则 $\tau_{\max}=1.38\dfrac{F}{\pi a^{2}}$、端点为 $1.23\dfrac{F}{\pi a^{2}}$，最大切应力比初等理论约大 4%；**只有当 $\nu=1/2$ 时，解答 (9-49) 才与初等理论的结果完全一致**。这组数字说明初等理论的剪切应力公式并非普遍精确，其误差随截面形状（狭长程度）与材料（$\nu$）变化。

### 8.5 矩形截面杆的弯曲

横截面为长宽各 $2a$（沿 $x$）与 $2b$（沿 $y$）的矩形。左右边界上 $\dfrac{\mathrm{d}y}{\mathrm{d}s}=0$；上下边界上 $x^{2}=a^{2}$。故由 (9-41) 取

$$
f\left(y\right)=\left[\frac{F}{2I_{y}}x^{2}\right]_{s}=\frac{Fa^{2}}{2I_{y}}\qquad\text{（常数）}
$$

对比椭圆情形：$f(y)$ 从二次函数退化为常数，这是**截面形状决定 $f$ 的取法**的又一例证。边界条件为

$$
\left(\varPhi\right)_{x=\pm a}=0,\qquad
\left(\varPhi\right)_{y=\pm b}=0
$$

方程 (9-40) 变为

$$
\nabla^{2}\varPhi=\frac{\nu}{1+\nu}\frac{F}{I_{y}}y
$$

右端只剩含 $\nu$ 的一项（$f'$ 为零）。

这是二阶线性非齐次方程，通解等于一个特解加齐次通解。选择前先看**对称性**：$\tau_{zx}$ 应是 $x$ 和 $y$ 的偶函数（截面与载荷都对称于两轴），于是由 (9-39) 第一式（$f$ 为常数），$\partial\varPhi/\partial y$ 也应是 $x,y$ 的偶函数，故 $\varPhi$ 应是 $x$ 的**偶**函数、$y$ 的**奇**函数。据此取

$$
\varPhi_{1}=\frac{\nu}{1+\nu}\frac{F}{6I_{y}}\left(y^{2}-b^{2}\right)y
\qquad\text{（特解：}y\text{ 的奇函数，且满足 }\left(\varPhi\right)_{y=\pm b}=0）
$$

$$
\varPhi_{2}=\sum_{m=1}^{\infty}A_{m}\cosh\frac{m\pi x}{b}\sin\frac{m\pi y}{b}
\qquad\text{（调和函数：偶/奇对称性合适）}
$$

用条件 $\left(\varPhi\right)_{x=\pm a}=0$ 定系数：把 $(b^{2}-y^{2})y$ 按正弦函数展开，两边乘 $\sin\dfrac{n\pi y}{b}$ 从 $-b$ 到 $b$ 积分，用三角函数正交性得

$$
A_{m}=\left(-1\right)^{m+1}\frac{2\nu Fb^{3}}
{\left(1+\nu\right)I_{y}\pi^{3}m^{3}\cosh\dfrac{m\pi a}{b}}
$$

代回并由 (9-39) 求应力分量：

$$
\tau_{zx}=\frac{F}{2I_{y}}\left(a^{2}-x^{2}\right)
+\frac{\nu}{1+\nu}\frac{F}{6I_{y}}\left(3y^{2}-b^{2}\right)
+\frac{\nu}{1+\nu}\frac{2Fb^{2}}{\pi^{2}I_{y}}
\sum_{m=1}^{\infty}\frac{\left(-1\right)^{m+1}\cosh\dfrac{m\pi x}{b}\cos\dfrac{m\pi y}{b}}
{m^{2}\cosh\dfrac{m\pi a}{b}}\tag{9-52}
$$

$$
\tau_{zy}=-\frac{\partial\varPhi}{\partial x}
=-\frac{\nu}{1+\nu}\frac{2Fb^{2}}{\pi^{2}I_{y}}
\sum_{m=1}^{\infty}\frac{\left(-1\right)^{m}\sinh\dfrac{m\pi x}{b}\sin\dfrac{m\pi y}{b}}
{m^{2}\cosh\dfrac{m\pi a}{b}}
$$

**结构读法**：$\tau_{zx}$ 的第一项 $\dfrac{F}{2I_{y}}\left(a^{2}-x^{2}\right)$ 正是初等理论的抛物线分布——初等理论假设横截面上只有平行于弯曲平面的切应力 $\tau_{zx}$ 且沿 $y$ 均匀，得到 $\tau_{zx}=\dfrac{F}{2I_{y}}\left(a^{2}-x^{2}\right)$、$\tau_{zy}=0$；其后各项（带 $\dfrac{\nu}{1+\nu}$ 因子与级数）是对初等理论的修正；$\tau_{zy}$ 在初等理论中被完全忽略，这里不为零。

最大切应力发生在**横轴两端**（$x=0,\ y=\pm b$ 的长边中点），利用 $I_{y}=\dfrac{\left(2b\right)\left(2a\right)^{3}}{12}=\dfrac{4}{3}a^{3}b$，得

$$
\tau_{\max}=\frac{3F}{8ab}\left[
1+\frac{\nu}{1+\nu}\frac{b^{2}}{a^{2}}
\left(\frac{2}{3}-\frac{4}{\pi^{2}}\sum_{m=1}^{\infty}
\frac{1}{m^{2}\cosh\dfrac{m\pi a}{b}}\right)\right]\tag{9-53}
$$

方括号等于 1 时即初等结果 $\dfrac{3F}{8ab}$（即 $3F/2A$，$A=4ab$ 为截面面积）。修正项随 $b/a$ 与 $\nu$ 增大而增大：截面越狭长（沿弯曲方向越高）、材料 $\nu$ 越大，弹性力学解与初等理论的差别越明显。

**弯曲问题最大切应力位置小结**：椭圆截面在**中心**（形心），矩形截面在**横轴两端**（垂直于弯曲平面的对称轴与周界的交点）。两者不一致并非矛盾，而是"位置取决于具体截面形状"的体现；共同点是都位于弯曲平面内的对称轴上。原文未给出一般截面最大切应力位置的普适判据，各截面须各自求解 (9-40) 后判断。

## 九、易混辨析与全章收束

**（1）扭转函数 $\varphi$ 与应力函数 $\varPhi$。** $\varphi$ 是位移量（翘曲函数，乘 $\alpha$ 后是真实的轴向位移），满足拉普拉斯方程 (9-2) 与诺伊曼条件 (9-4)，只确定到相差一个常数；$\varPhi$ 是应力量，满足泊松方程 (9-8) 与狄利克雷型条件 (9-10)（多连通时为 (9-9)）。二者由柯西–黎曼型关系 $\partial\varPhi/\partial y=\partial\varphi/\partial x-y$、$-\partial\varPhi/\partial x=\partial\varphi/\partial y+x$ 联系。记号相近而身份不同，混用会连方程带边界条件一起写错。特别注意扭转问题中的 $\varPhi$ 与弯曲问题中的 $\varPhi$ 虽同名，但方程不同：前者右端为 $-2$，后者右端为 $\dfrac{\nu}{1+\nu}\dfrac{F}{I_{y}}y-f'(y)$，且应力–函数关系 (9-7) 与 (9-39) 也不同。

**（2）开口与闭口薄壁。** 开口按狭矩形叠加，$D=\dfrac{1}{3}\sum a_{i}b_{i}^{3}$（正比于 $\delta^{3}$），长边中点切应力由 (9-33) 给出；闭口 $D=\dfrac{4A^{2}\delta}{l}$（正比于 $A^{2}\delta$），剪流 $\tau\delta=M/2A$ 沿中线守恒、最大切应力在最薄处。同样的中线与壁厚，闭口的抗扭刚度大数个量级，物理原因是薄膜可被孔洞上的平板整体抬起（闭口）还是只能从边界张起一条窄脊（开口）。两套公式不可互用：把闭口当开口算会严重低估刚度，反之会高估。

**（3）弯曲问题中的 $f(y)$ 与截面形状。** $f(y)$ 是为化简边界条件而引入的可选函数，取法由周界形状决定（椭圆给二次函数、矩形给常数），选择自由度来自 $\tau_{zx}$ 中可调成分与 $\partial\varPhi/\partial y$ 之间的冗余；不同的合法取法给出不同的 $\varPhi$ 与方程右端，但应力相同。它不是物理量，不能从 $f(y)$ 的形式直接读出应力分布。

**（4）弯曲应力与 $\nu$ 有关，扭转应力与 $\nu$ 无关。** 扭转的全部应力公式 (9-20)–(9-33) 不含弹性常数，$\nu$ 只通过 $M=\alpha GD$ 影响 $\alpha$；弯曲的应力公式 (9-43)–(9-53) 处处带 $\dfrac{\nu}{1+\nu}$ 因子。根源在协调方程：扭转的 $\nabla^{2}\tau_{zx}=0$、$\nabla^{2}\tau_{zy}=0$ 无源，弯曲的 $\nabla^{2}\tau_{zx}=-\dfrac{F}{(1+\nu)I_{y}}$ 有含 $\nu$ 的源项。由此也可理解：为什么椭圆弯曲的误差随 $\nu$ 变化（$b\gg a$ 时达 14%），而椭圆扭转的应力与 $\nu$ 无关。

**（5）单连通与多连通。** $\varPhi=0$ 的齐次边界条件只在单连通截面成立；多连通时内周界的 $k_{i}$ 是未知量，$D$ 要补 $2\sum k_{i}A_{i}$（式 (9-14)），方程靠应力环量条件 (9-19) 补足。厚壁圆筒与闭口薄壁杆都属此类。

**全章三条贯穿线索**：

1. **圣维南放松端部，半逆假设入口**。扭转从位移形态 (9-1) 入手，弯曲从材料力学应力 (9-38) 入手；两种入口最终都归结为横截面上的二维边值问题（拉普拉斯或泊松方程 + 周界条件），端部只剩静力等效条件，侧面条件永远逐点满足。端面条件往往"自动满足"或只剩一个定常数的条件——这不是巧合，而是合理半逆假设的自洽性体现。
2. **一个泊松方程加零边界值等价于一块受压薄膜**。(9-8)–(9-10) 与 (9-15)–(9-16) 的同构使薄膜比拟既是定性工具（切应力线、最大切应力位置），又是定量工具（狭矩形、开口与闭口薄壁的全部公式、应力环量）。弯曲问题 (9-40)–(9-42) 仍是泊松方程加零边界值，同样可比拟求解。
3. **$D$（扭转）与 $\tau_{zx}$（弯曲）把几何、材料、载荷串起来**。各典型截面的 $D$：椭圆 $\dfrac{\pi a^{3}b^{3}}{a^{2}+b^{2}}$、厚壁圆筒 $\dfrac{\pi}{2}\left(b^{4}-a^{4}\right)$、狭矩形 $\dfrac{ab^{3}}{3}$、开口组合 $\dfrac{1}{3}\sum a_{i}b_{i}^{3}$、闭口 $\dfrac{4A^{2}\delta}{l}$、矩形 $ab^{3}\beta$。比较 $D$ 即比较抗扭能力；弯曲的 $\tau_{zx}$ 首项回到初等理论，修正项度量初等理论的适用范围。

最后把最易错的几处集中列出：

- 把 (9-10)（$\varPhi=0$）用于多连通截面，漏掉 $2\sum k_{i}A_{i}$ 项。
- 把"最大切应力在周界"（扭转）误用于弯曲：椭圆弯曲的最大切应力在中心，矩形在横轴两端。
- 混淆 $\varphi$（调和、诺伊曼条件）与 $\varPhi$（泊松、狄利克雷条件），或混淆扭转的 $\varPhi$ 与弯曲的 $\varPhi$。
- 忘记 $\nabla^{2}\varPhi=-2$ 中的 $-2$ 来自与位移解法的一致性，不是任意约定；忘记弯曲方程 (9-40) 的 $\dfrac{\nu}{1+\nu}$ 系数与 $f'(y)$ 项。
- 忘记 $k=0$ 是"杆无扭转"这一题设条件的产物，不是数学上的必然。
- 把狭矩形近似 (9-26)–(9-28) 用于边长比不大的矩形；对开口薄壁联结处的局部应力不作校核。
- 忘记弯曲切应力对 $\nu$ 的依赖：初等理论只在特定极限（如 $b\ll a$ 的椭圆、$\nu=1/2$ 的圆截面）下才与弹性力学解一致。
- 对闭口薄壁把 $\tau\delta=M/2A$ 用于壁厚急剧变化或凹角处而不考虑应力集中。

本章的逻辑可以概括为一句话：**用圣维南原理把端部条件放松成静力等效，用半逆解法把空间问题压成横截面上的二维边值问题；扭转沿位移（$\varphi$）与应力（$\varPhi$）两条对偶路线汇于抗扭刚度 $D$，弯曲以 $f(y)$ 的选择把边界条件化齐次；再借薄膜比拟把方程同构变成几何直觉与薄壁工程公式，并在每一处近似（狭长、薄壁、端部放松、初等理论）旁边标明它的适用边界。**

## 十、例题选解

以下三题覆盖本章最常考的三类计算：非圆截面扭转的应力解法全过程、闭口薄壁杆的剪流联立计算、弯曲切应力与初等理论的数值比较，分别改编自教材习题 9-3、9-4（题设数据自编，改写为不依赖原图的自包含表述）与按 §8.4 圆截面公式自编。每题给完整解答，点评指出最容易出错的一步。

**例题 9-1（等边三角形截面的扭转）**　等直钢杆的横截面为等边三角形，高 $h=120\ \mathrm{mm}$，两端受静力等效的扭矩 $M=1\ \mathrm{kN\cdot m}$，材料剪切模量 $G=80\ \mathrm{GPa}$。取形心为原点、$y$ 轴沿对称轴指向顶点，顶点位于 $(0,\ 2h/3)$，底边为 $y=-h/3$。用应力解法求应力分量、抗扭刚度、单位长度扭转角与最大切应力（考察远离端部的区段）。

**解**　截面单连通，按应力解法路线：在周界条件 (9-10) 下解泊松方程 (9-8) 求 $\varPhi$，由 (9-7) 得应力，由 (9-12) 得 $D$。三条边的方程为

$$
f_1=y+\frac{h}{3}=0,\qquad f_2=\sqrt{3}x+y-\frac{2h}{3}=0,\qquad f_3=-\sqrt{3}x+y-\frac{2h}{3}=0 .
$$

周界条件要求 $\varPhi$ 在三边上同时为零。沿用椭圆截面"由周界方程反推 $\varPhi$ 形式"的做法（§6.1 取 $\varPhi=B\times$边界方程），这里三个因子都是一次式，自然取连乘积

$$
\varPhi=Cf_1f_2f_3=C\left(y+\frac{h}{3}\right)\left[\left(y-\frac{2h}{3}\right)^{2}-3x^{2}\right],
$$

它在三边上自动为零。展开后代入 (9-8)，$x$、$y$ 的一次项恰好相消（这是"等边"的产物），只剩常数：

$$
\nabla^{2}\varPhi=C\left(-4h\right)=-2\qquad\Longrightarrow\qquad C=\frac{1}{2h}.
$$

由 (9-7) 得应力分量

$$
\tau_{zx}=\frac{\alpha G}{2h}\left(3y^{2}-2hy-3x^{2}\right),\qquad
\tau_{zy}=\frac{3\alpha Gx}{h}\left(y+\frac{h}{3}\right),
$$

端部合力条件 $\iint_R\tau_{zx}\,\mathrm{d}x\mathrm{d}y=\iint_R\tau_{zy}\,\mathrm{d}x\mathrm{d}y=0$ 可逐项积分验证成立。高度为 $y$ 处截面的半宽为 $x_b=\dfrac{2h/3-y}{\sqrt{3}}$，代入 (9-12) 逐层积分（被积函数是 $y$ 的三次多项式，初等积分即得）：

$$
D=2\int_{-h/3}^{2h/3}\!\int_{-x_b}^{x_b}\varPhi\,\mathrm{d}x\,\mathrm{d}y=\frac{\sqrt{3}\,h^{4}}{45}=7.98\times10^{6}\ \mathrm{mm}^{4},
$$

$$
\alpha=\frac{M}{GD}=\frac{45M}{\sqrt{3}\,Gh^{4}}
=\frac{45\times10^{6}}{\sqrt{3}\times8\times10^{4}\times120^{4}}
=1.57\times10^{-6}\ \mathrm{rad/mm}\ (=0.090^\circ/\mathrm{m}).
$$

最大切应力的位置用薄膜比拟判断（§5.3：最大切应力必在周界上，对应薄膜斜率最大处）。由三重对称只需查底边 $y=-h/3$：其上 $\tau_{zy}=0$，而

$$
\tau_{zx}=\frac{\alpha G}{2h}\left(h^{2}-3x^{2}\right)
$$

在边中点 $x=0$ 处最大，值为 $\alpha Gh/2$，向两底角衰减为零；两条斜边由对称同理，顶点 $(0,\ 2h/3)$ 处 $\tau_{zx}=\tau_{zy}=0$（尖角处薄膜贴底）。于是

$$
\tau_{\max}=\frac{\alpha Gh}{2}=\frac{45M}{2\sqrt{3}\,h^{3}}
=\frac{45\times10^{6}}{2\sqrt{3}\times120^{3}}=7.52\ \mathrm{MPa},
$$

发生在三条边的中点。顺带一提：薄膜在形心处最高（$\varPhi_{\max}=2h^{2}/27$），斜率为零，故形心处切应力亦为零——切应力为零的点不只在角上。

**点评**　本题的模板价值在第一步：多边形截面每条边都是一次方程，**线性因子的连乘积自动满足周界条件**，这是椭圆截面"边界方程反推法"的普适化，键槽、花键等工程截面的解法同源（对不等边的三角形，一次项不再相消，三次式便不再是解）。最易错的一步是最大切应力的位置：直觉以为尖角（顶点）处应力集中，恰好相反——顶点处切应力为零，最大在三边中点。与半圆槽（§6.2）合起来才是完整图像：**外凸尖角松弛、内凹槽底集中**。另一个易错是把 $D$ 当极惯性矩 $I_{\mathrm{p}}$ 代材料力学公式：等边三角形 $D=\dfrac{\sqrt{3}}{80}s^{4}$、$I_{\mathrm{p}}=\dfrac{\sqrt{3}}{48}s^{4}$（$s$ 为边长），$D$ 只有 $0.6I_{\mathrm{p}}$，误代会把扭转角算小 40%。

**例题 9-2（双室闭口薄壁杆的扭转）**　闭口薄壁杆的中线外框为 $300\times200\ \mathrm{mm}$ 矩形，中间一道竖直腹板把截面分成左、右两室，两室中线尺寸分别为 $100\times200$ 与 $200\times200\ \mathrm{mm}$。壁厚沿各段均匀：左室外壁 $\delta_{1}=4\ \mathrm{mm}$，右室外壁 $\delta_{2}=6\ \mathrm{mm}$，腹板 $\delta_{3}=5\ \mathrm{mm}$。材料 $G=80\ \mathrm{GPa}$，两端受静力等效扭矩 $M=10\ \mathrm{kN\cdot m}$。求各壁切应力与单位长度扭转角（薄壁近似，考察远离端部与角点的区段）。

**解**　双孔闭口截面按 §7.2 的两孔情形处理。设左、右室剪流分别沿各自中线逆时针绕行，腹板剪流以沿左室方向为正。由薄膜比拟，两室上方平板高度 $h_{1}=\tau_{1}\delta_{1}$、$h_{2}=\tau_{2}\delta_{2}$，腹板连接两块高度不同的平板，其切应力来自高度差：

$$
\tau_{3}=\frac{h_{1}-h_{2}}{\delta_{3}}=\frac{\tau_{1}\delta_{1}-\tau_{2}\delta_{2}}{\delta_{3}} .
$$

未知量为 $\tau_{1},\tau_{2},\alpha$（$\tau_{3}$ 由上式表出），恰好三个方程：扭矩方程（薄膜下总体积的两倍）与沿两室中线的应力环量方程 (9-19)。腹板是两室的公共边，绕两室经过它时方向相反，故 $\tau_{3}$ 在两式中一正一负：

$$
M=2A_{1}\delta_{1}\tau_{1}+2A_{2}\delta_{2}\tau_{2},\qquad
\tau_{1}l_{1}+\tau_{3}l_{3}=2G\alpha A_{1},\qquad
\tau_{2}l_{2}-\tau_{3}l_{3}=2G\alpha A_{2},
$$

其中 $A_{1}=2\times10^{4}$、$A_{2}=4\times10^{4}\ \mathrm{mm^{2}}$，$l_{1}=600$、$l_{2}=800$、$l_{3}=200\ \mathrm{mm}$。把腹板关系代入两个环量方程：

$$
1.6\times10^{5}\tau_{1}+4.8\times10^{5}\tau_{2}=10^{7},\qquad
760\tau_{1}-240\tau_{2}=3.2\times10^{9}\alpha,\qquad
-160\tau_{1}+1040\tau_{2}=6.4\times10^{9}\alpha .
$$

消去 $\alpha$：第一环量式乘 2 与第二式相减，得 $1680\tau_{1}=1520\tau_{2}$，即 $\tau_{2}=1.105\tau_{1}$；代回扭矩方程解出

$$
\tau_{1}=14.48\ \mathrm{MPa},\qquad
\tau_{2}=16.01\ \mathrm{MPa},
$$

$$
\tau_{3}=\frac{4\times14.48-6\times16.01}{5}=-7.62\ \mathrm{MPa},\qquad
\alpha=\frac{600\tau_{1}+200\tau_{3}}{3.2\times10^{9}}
=2.24\times10^{-6}\ \mathrm{rad/mm}\ (=0.128^\circ/\mathrm{m}).
$$

$\tau_{3}$ 为负，说明腹板剪流实际沿右室方向：左室剪流 $\tau_{1}\delta_{1}=57.9\ \mathrm{N/mm}$ 小于右室的 $96.0\ \mathrm{N/mm}$，腹板净剪流是两者之差 $38.1\ \mathrm{N/mm}$。最大切应力在右室外壁，$\tau_{\max}=16.0\ \mathrm{MPa}$。

独立校核（能量）：单位杆长应变能 $U=\sum\dfrac{(\tau_{i}\delta_{i})^{2}l_{i}}{2G\delta_{i}}=11.19\ \mathrm{N\cdot mm/mm}$，与外功 $M\alpha/2=11.19\ \mathrm{N\cdot mm/mm}$ 相等，能量守恒得到满足。

**点评**　最易错的一步是腹板剪流的符号：腹板是公共边，绕左室与绕右室经过它时方向相反，两个环量方程中 $\tau_{3}$ 必须一正一负，净剪流是两室剪流**之差**而非之和——符号搞反，扭矩分配与 $\alpha$ 全错。其次是"多室靠 $\alpha$ 联成一体"：全杆只有一个单位长度扭转角，两个环量方程正是变形协调条件（开口组合截面"同 $\alpha$"的闭口版），若对两室分别套单室公式 (9-34)、(9-35)，等于丢掉协调，结果无意义。退化自检：两室等厚等尺寸时对称性给出 $\tau_{1}=\tau_{2}$，于是 $\tau_{3}=0$，中间腹壁无切应力——这正是习题 9-4 要证明的结论；本题两室不对称，腹板剪流不为零，可视为该题的推广。

**例题 9-3（圆截面弯曲切应力：弹性解与初等理论的比较）**　圆截面悬臂柱形杆，半径 $a=40\ \mathrm{mm}$，自由端受沿 $x$ 轴方向的切向集中力 $F=20\ \mathrm{kN}$（作用于弯曲中心，杆只弯不扭），材料 $\nu=0.3$。求横截面上的最大切应力，与材料力学初等理论比较误差，并指出初等理论忽略了哪个应力分量（考察远离端部的区段）。

**解**　圆截面即 §8.4 椭圆取 $a=b$ 的特例，直接用该节结果。$I_{y}=\dfrac{\pi a^{4}}{4}=2.01\times10^{6}\ \mathrm{mm^{4}}$，并记基准值 $\dfrac{F}{\pi a^{2}}=3.98\ \mathrm{MPa}$。

在横轴（$x=0$）上 $\tau_{zy}=0$，切应力分布由式 (9-49) 给出：

$$
\left(\tau_{zx}\right)_{x=0}=\frac{3+2\nu}{8\left(1+\nu\right)}\frac{Fa^{2}}{I_{y}}
\left(1-\frac{1-2\nu}{3+2\nu}\frac{y^{2}}{a^{2}}\right).
$$

$\nu=0.3$ 时括号内 $y^{2}$ 项的系数 $\dfrac{1-2\nu}{3+2\nu}=\dfrac{1}{9}$，即 $\tau_{zx}$ 沿 $y$ 按 $1-\dfrac{y^{2}}{9a^{2}}$ 缓变。最大值在圆心处，由式 (9-50)：

$$
\tau_{\max}=\frac{3+2\nu}{2\left(1+\nu\right)}\frac{F}{\pi a^{2}}
=\frac{3.6}{2.6}\times3.98=1.385\times3.98=5.51\ \mathrm{MPa},
$$

横轴两端 $\left(0,\ \pm a\right)$ 处由式 (9-51) 为 $\dfrac{1+2\nu}{1+\nu}\dfrac{F}{\pi a^{2}}=1.231\times3.98=4.90\ \mathrm{MPa}$，中心比两端大 $1/8$。

初等理论（对圆截面用 $\tau=\dfrac{FS^{*}}{I_{y}b}$ 型公式积分）给出沿 $y$ 均匀的抛物线 $\tau_{zx}=\dfrac{4F}{3\pi a^{2}}\left(1-\dfrac{x^{2}}{a^{2}}\right)$，最大值在中性轴：

$$
\left(\tau_{\max}\right)_{\text{初等}}=\frac{4F}{3\pi a^{2}}=5.31\ \mathrm{MPa},
$$

比弹性解小约 $3.9\%$。

初等理论完全忽略的 $\tau_{zy}$，其分布为 $\tau_{zy}=-\dfrac{1+2\nu}{1+\nu}\dfrac{F}{\pi a^{2}}\dfrac{xy}{a^{2}}$，最大值 $\dfrac{1+2\nu}{2\left(1+\nu\right)}\dfrac{F}{\pi a^{2}}=2.45\ \mathrm{MPa}$，发生在与横轴成 $45^\circ$ 的周界点 $\left(\pm\dfrac{a}{\sqrt{2}},\ \pm\dfrac{a}{\sqrt{2}}\right)$ 处——达 $\tau_{\max}$ 的 44%，并非高阶小量。该点 $\tau_{zx}=\tau_{zy}=2.45\ \mathrm{MPa}$，合成切应力 $\sqrt{2}\times2.45=3.46\ \mathrm{MPa}$，仍小于圆心值，确认最大切应力在圆心。

**点评**　本题的关键是记清两套理论差在哪：初等理论假设切应力沿 $y$ 均匀且只有 $\tau_{zx}$，弹性解把两点都推翻——$\tau_{zx}$ 沿 $y$ 以 $1-\dfrac{y^{2}}{9a^{2}}$ 变化（$\nu=0.3$ 时），且 $\tau_{zy}$ 不为零。最易错的一步是判断最大切应力的位置：若把扭转问题“最大切应力在周界上”（§5.3）的结论搬过来，会到周界上找最大值，而弯曲问题的最大切应力恰在**形心**（§8.4 小结），这是两种问题在薄膜比拟图像上的本质区别。数值自检有两条：一是令 $\nu=\dfrac{1}{2}$，$y^{2}$ 项系数 $\dfrac{1-2\nu}{3+2\nu}\to0$、中心系数 $\dfrac{3+2\nu}{2\left(1+\nu\right)}\to\dfrac{4}{3}$，$\tau_{zx}$ 退化为初等抛物线，与初等理论严格一致（但 $\tau_{zy}$ 仍不为零）；二是误差随 $\nu$ 与截面形状变化——圆截面只差 4%，狭长椭圆（$b\gg a$）可达 14%（§8.4），说明初等剪切公式的精度并非普遍保证。
