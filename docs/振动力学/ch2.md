## 本章导读

第 2 章把第 1 章的单自由度结论推广到多个自由度。新增的核心困难只有一个：各坐标通过质量和刚度互相牵连，方程不再是一个标量方程，而是一组耦合方程。本章的全部工作，就是找到一组“天然坐标”，把这组耦合方程重新拆开。

主线可以概括为五个问题：

1. **怎么建模**：选广义坐标，写出 $M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0$；惯性耦合与弹性耦合是坐标选择的结果，不是系统的固有属性。
2. **自由振动怎么解**：假设同步运动，得到广义本征问题 $K\boldsymbol\varphi=\omega^2M\boldsymbol\varphi$；解出固有频率 $\omega_j$ 和振型 $\boldsymbol\varphi_j$，并证明振型关于 $M$、$K$ 正交。
3. **受迫振动怎么算**：用振型矩阵做坐标变换，把方程解耦成 $n$ 个单自由度问题，再用振型叠加、机械阻抗或拉普拉斯变换求响应；共振时位移分布等于该阶振型。
4. **有阻尼怎么办**：比例阻尼（$C=aM+bK$）下实模态仍然可用；非比例阻尼必须升到 $2n$ 维状态空间，用左右复本征向量和双正交关系解耦。
5. **工程上怎么用**：动力消振器在反共振点用弹簧力抵消激振力；代价是引入新的共振峰和很窄的有效频带。

阅读时请始终抓住三个区分：**惯性耦合与弹性耦合**（坐标选择）、**实模态与复模态**（阻尼是否比例、矩阵是否对称）、**自由振动与受迫振动**（是否含稳态项）。本章公式比第 1 章多，但每一条都只是“同一个解耦思想”在不同情形下的写法。

## §2.1.1–§2.1.2 这一片段要解决的两个问题

单自由度系统里，一个坐标、一个方程、一个固有频率，一套流程就够。到了多自由度，“一个”全部变成“一组”：各坐标之间通过质量和刚度互相牵连，运动方程从标量方程变成一组耦合的常微分方程。所以本片段实际上只处理两件事。

第一件（§2.1.1）是**建模**：怎么把一个由多个刚体、多个弹簧组成的真实系统，写成矩阵形式的运动方程 $M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0$。原文给了三条路线——牛顿/达朗贝尔（矢量力学）、柔度影响系数、拉格朗日方程——并强调它们指向同一个方程。

第二件（§2.1.2）是**解方程**：这个矩阵方程怎么解，解出来的东西是什么。答案不是一个数，而是一组“频率+振型”的配对；并且这些配对彼此正交，正是靠着正交性，那组耦合的方程才能被拆成 $n$ 个互不相干的单自由度方程。

有两点前提必须先说清楚，因为它们贯穿整个片段：本片段讨论的是**线性、定常（$M$、$K$ 不随时间变化）、无阻尼、自由振动**的系统。阻尼、外激励、非定常参数全都不在范围内，后面各章节才处理。

---

## 从“选几个坐标”开始：自由度的确定

要建立方程，第一步需要做的不是推导，而是**数独立坐标的个数**。这个个数就是系统的自由度 $n$；这 $n$ 个独立坐标称为**广义坐标**。广义坐标不一定是几何上的位移，可以是转角、可以是某两点距离的变化，只要它们能唯一确定系统的位形、又彼此独立即可。多自由度系统的一切麻烦，都源于“坐标怎么选”——这一点在本节后半段会以“耦合”的形式反复出现。

### 一个贯穿全节的例子：刚硬翼段

原文用的是一个气动弹性里常见的模型（图 2.1.1）：一段**刚硬**（不发生弹性变形）的翼段，由一根线弹簧和一根扭转弹簧支撑，不考虑水平方向运动，也没有外载荷。符号含义如下：

| 符号 | 含义 | 单位 |
|---|---|---|
| $m$ | 翼段质量 | kg |
| $J_{0}$ | 翼段绕**质心**的转动惯量 | kg·m² |
| $K_h$ | 线弹簧刚度系数（抵抗沉浮） | N/m |
| $K_\alpha$ | 扭转弹簧刚度系数（抵抗俯仰） | N·m/rad |
| $b$ | 质心到弯心（弹簧支撑点）的距离 | m |

广义坐标选两个：$h$ 是**弯心偏离平衡位置的位移**，$\alpha$ 是**翼段绕弯心的转角**，均以图上标注方向为正。因为翼段是刚硬的，两个坐标就足以确定它的位形，所以 $n=2$。

后面所有推导都在这一个系统上做，三条路线得到的都是同一个方程，这本身就是一个重要结论：**方程不因方法而变，只因坐标而变。**

---

## 路线一：牛顿/达朗贝尔原理（矢量力学）

这一路线要解决的问题最直接：分别对翼段写**平移平衡**和**转动平衡**。因为是自由振动，没有外载荷，唯一的外加效应是惯性力（达朗贝尔原理把惯性力当作一种“力”搬到受力图里，图 2.1.2）。于是得到

$$
\begin{aligned}
m\ddot h + mb\ddot\alpha + K_h h &= 0\\
mb\ddot h + (J_0+mb^2)\ddot\alpha + K_\alpha\alpha &= 0
\end{aligned}\tag{2.1.1}
$$

逐项读这个方程：$m\ddot h$ 是平移惯性力；$mb\ddot\alpha$ 是**转角加速度激起的平移惯性力**（质心在弯心上方 $b$ 处，绕弯心转 $\ddot\alpha$ 会让质心产生 $b\ddot\alpha$ 的线加速度）；$K_h h$ 是线弹簧的恢复力。第二式同理，其中 $(J_0+mb^2)$ 是**平行轴定理**给出的、翼段对弯心的转动惯量。

为书写简洁，原文引入两个记号：$S_\alpha=mb$ 称为质量对弯心的**静矩**（kg·m），$J_\alpha=J_0+mb^2$ 为绕弯心的转动惯量，于是

$$
\begin{aligned}
m\ddot h + S_\alpha\ddot\alpha + K_h h &= 0\\
S_\alpha\ddot h + J_\alpha\ddot\alpha + K_\alpha\alpha &= 0
\end{aligned}\tag{2.1.2}
$$

写成矩阵形式即

$$
M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0 \tag{2.1.3}
$$

其中

$$
\boldsymbol x=\begin{bmatrix}h\\ \alpha\end{bmatrix},\quad
M=\begin{bmatrix}m & S_\alpha\\ S_\alpha & J_\alpha\end{bmatrix},\quad
K=\begin{bmatrix}K_h & 0\\ 0 & K_\alpha\end{bmatrix}\tag{2.1.4}
$$

$M$ 由惯性参数组成，又称**惯性矩阵**，其元素称为**质量影响系数**；$K$ 由弹性参数组成，又称**弹性矩阵**，其元素称为**刚度影响系数**。两个系数的定义方式完全对称，值得逐字记住：

- $m_{ij}$：只让坐标 $j$ 有单位加速度、其余坐标加速度为零时，需要在坐标 $i$ 上施加的力；且 $m_{ij}=m_{ji}$。
- $k_{ij}$：只让坐标 $j$ 有单位位移、其余坐标位移为零时，需要在坐标 $i$ 上施加的力；且 $k_{ij}=k_{ji}$。

对称性来自线性系统的互易性（ Maxwell-Betti 互等定理的思想），这也是后面所有“矩阵对称”结论的根源。

**关键观察：** $M$ 的非对角元 $S_\alpha=mb\neq0$，说明两个方程通过惯性项互相牵连，称存在**惯性耦合**；而 $K$ 是对角阵，说明不存在**弹性耦合（刚度耦合）**。但这不是系统的“本质属性”，而是坐标选择的结果。原文马上验证了这一点：若把坐标原点从弯心改到**质心**（此时 $h$ 指质心位移），运动方程变为

$$
\begin{aligned}
m\ddot h + K_h(h-b\alpha) &= 0\\
J_0\ddot\alpha + K_\alpha\alpha + K_h(b\alpha-h)b &= 0
\end{aligned}\tag{2.1.5}
$$

即

$$
\begin{bmatrix}m&0\\0&J_0\end{bmatrix}\begin{bmatrix}\ddot h\\ \ddot\alpha\end{bmatrix}
+\begin{bmatrix}K_h & -K_hb\\ -K_hb & K_\alpha+K_hb\end{bmatrix}\begin{bmatrix}h\\ \alpha\end{bmatrix}
=\begin{bmatrix}0\\0\end{bmatrix}\tag{2.1.6}
$$

现在 $M$ 是对角阵（无惯性耦合），$K$ 有非对角元（有弹性耦合）。**同一个系统，换个坐标就把耦合从质量矩阵搬到了刚度矩阵。** 所以原文明确下结论：坐标耦合不是系统的固有特征。

这句话为下一节铺路：既然耦合是坐标造成的，那么是否存在某个坐标系，使 $M$、$K$ **同时**为对角阵？若存在，各坐标就彻底独立，可以逐个按第一章的单自由度方法求解——这样的坐标叫**主坐标**或**模态坐标**。§2.1.2 的全部工作，本质上就是在找它。

---

## 路线二：柔度影响系数方法

这一路线解决的是同一个问题（写出方程），但借的是**静力学**的思路：与其问“位移产生多大的力”，不如反过来问“单位力产生多大的位移”。后者在结构分析里更容易通过静力试验或有限元得到。

**柔度影响系数** $F_{ij}$ 的定义：在广义坐标 $j$ 上作用单位力、其余坐标上不作用力时，在广义坐标 $i$ 上产生的位移。同样有 $F_{ij}=F_{ji}$，单位是 m/N（对应转角则是 rad/(N·m)）。

对翼段系统，设 $Q_1$、$Q_2$ 分别是与 $h$、$\alpha$ 对应的**广义力**，则

$$
\begin{aligned}
h &= F_{11}Q_1+F_{12}Q_2\\
\alpha &= F_{21}Q_1+F_{22}Q_2
\end{aligned}\tag{2.1.7}
$$

对本系统，由定义可直接读出 $F_{11}=1/K_h$、$F_{22}=1/K_\alpha$、$F_{12}=F_{21}=0$：沉浮方向的单位力不会引起转角，反之亦然，因为两个弹簧在弯心处是“各管一摊”的。

自由振动时没有外载荷，作用在系统上的只有惯性力，因此广义力就是惯性力的负值：

$$
\begin{aligned}
Q_1 &= -m(\ddot h+b\ddot\alpha)\\
Q_2 &= -mb\ddot h-(J_0+mb^2)\ddot\alpha
\end{aligned}\tag{2.1.8}
$$

把式 (2.1.8) 代入式 (2.1.7)，得到

$$
\begin{aligned}
h &= -\frac{1}{K_h}\left(m\ddot h+mb\ddot\alpha\right)\\
\alpha &= -\frac{1}{K_\alpha}\left[mb\ddot h+(J_0+mb^2)\ddot\alpha\right]
\end{aligned}
$$

写成矩阵形式即

$$
FM\ddot{\boldsymbol x}+\boldsymbol x=\boldsymbol 0\tag{2.1.10}
$$

其中

$$
F=\begin{bmatrix}1/K_h & 0\\ 0 & 1/K_\alpha\end{bmatrix}\tag{2.1.11}
$$

$F$ 称为**柔度矩阵**，对称，且与刚度矩阵互为逆矩阵 $F=K^{-1}$。若再记

$$
D=FM\tag{2.1.12}
$$

称 $D$ 为**动力矩阵**。这里有一个容易忽视的细节：$F$ 和 $M$ 各自对称，但**它们的乘积 $D$ 一般不对称**。这一点在后面化成标准本征方程时会再出现。

原文随后用刚度影响系数把同一件事又做了一遍（$Q_i=k_{ij}x_j$，$k_{11}=K_h$、$k_{22}=K_\alpha$、$k_{12}=0$），代回后得到的正是式 (2.1.1)——**两种影响系数方法给出的方程完全相同**。

### 一个很重要的适用边界：$F=K^{-1}$ 不是永远成立

$F$ 和 $K$ 互为逆矩阵，但这句话有前提：

- 系统**没有刚体自由度**时，固定其余坐标、让某一个坐标产生单位位移是可行的，据此能确定各坐标上的力，所以 $K$ 总是存在的；同时单位力只引起弹性位移，$F$ 也存在，二者互逆。
- 系统**存在刚体运动模式**（例如整体可以自由平移）时，$K$ 奇异，$K^{-1}$ 不存在；更重要的是，此时施加力会产生**刚体位移**，弹性位移无法确定，$F$ 也无从谈起。这一情形下，$K$ 的特征值会出现零，对应零固有频率（刚体模态）。

所以原文的结论是：结构力学分析里**主要用刚度矩阵 $K$**，式 (2.1.3) 是研究无阻尼多自由度系统振动特性的主要形式；柔度法在“解法上可行性更好”（尤其是手算静位移容易），但作为方程的通用载体不如刚度形式。**记忆要点：柔度矩阵只对“有弹性约束、能抵抗所有方向”的系统才存在。**

---

## 路线三：拉格朗日方程方法

这条路线不问受力，只问能量。它解决的问题是：当系统复杂到“画受力图”变得很痛苦时，怎样系统化地得到方程。

对翼段，取广义坐标 $q_1=h$、$q_2=\alpha$，$n=2$。动能是平动动能加转动动能：

$$
T=\frac12 m(\dot h+\dot\alpha b)^2+\frac12 J_0\dot\alpha^2=\frac12\dot{\boldsymbol x}^{\mathrm T}M\dot{\boldsymbol x}\tag{2.1.15}
$$

注意 $\dot h+b\dot\alpha$ 是**质心的线速度**（弯心速度加上绕弯心转动带来的速度），这一步是本路线唯一需要动点几何的地方。势能是两个弹簧的应变能：

$$
V=\frac12 K_h h^2+\frac12 K_\alpha\alpha^2=\frac12\boldsymbol x^{\mathrm T}K\boldsymbol x\tag{2.1.16}
$$

两个二次型中的 $M$、$K$ 与式 (2.1.4) 完全一致——这一点很有启发性：**质量矩阵和刚度矩阵就是动能、势能二次型的系数矩阵**，并不神秘。无阻尼自由振动没有非保守广义力，广义力为零，把 $T$、$V$ 代入拉格朗日方程，得到的就是式 (2.1.3)。

### 三条路线怎么选

| 方法 | 出发点 | 适合的情形 | 局限 |
|---|---|---|---|
| 牛顿/达朗贝尔 | 质点（刚体）受力分析 | 自由度少、受力关系直观 | 复杂系统画受力图和矢量关系很麻烦 |
| 柔度影响系数 | 单位力下的静位移 | 静位移容易求、系统无刚体模态 | 有刚体自由度时 $F$ 不存在 |
| 拉格朗日方程 | 动能、势能（标量） | 复杂多自由度系统 | 需要正确写出能量表达式 |

原文的取舍很明确：自由度少时前两种“物理概念清晰、方便”；系统复杂时“分析质点的受力状态以及力与位移的矢量关系是复杂的，但写出系统的动能和势能函数是比较容易的”，所以拉格朗日方程具有优越性。

---

## 2.1.2 本征解：先猜“同步运动”，再把问题变成代数问题

### 为什么要假设所有坐标同频同相

现在手上是 $n$ 自由度无阻尼自由振动方程

$$
M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0\tag{2.1.17}
$$

$M$、$K$ 为 $n$ 阶对称方阵，$\boldsymbol x^{\mathrm T}=[x_1\ x_2\ \cdots\ x_n]$ 是广义坐标列向量。与式 (2.1.3) 形式相同，但这里针对的是一般结构动力学系统，所以下面的求解方法对翼段同样适用。

这一节要解决的问题是：$n$ 个互相耦合的二阶常微分方程怎么解。直接硬解几乎不可能，于是采用**试解**的思路——先猜一种特殊的运动形式，看它能不能成立，成立的条件是什么。

猜测的依据来自单自由度的经验：无阻尼系统自由振动的解是简谐的。把它推广到 $n$ 维，假设

$$
\boldsymbol x=a\boldsymbol\varphi\sin(\omega t+\theta)\tag{2.1.18}
$$

这里 $\boldsymbol\varphi^{\mathrm T}=[\varphi_1\ \varphi_2\ \cdots\ \varphi_n]$ 由**各坐标简谐振动振幅的比值**组成；$a$ 是统一幅值尺度、$\theta$ 是统一初相位、$\omega$ 是统一圆频率（rad/s）。这个试解表达了一个很强的假设：**所有坐标同时以相同的频率和相位振动，只是振幅不同**——这叫同步运动假设。它并非凭空规定，而是因为只有当各坐标“步调一致”时，惯性力与弹性力才可能在整个运动过程中始终保持比例、互相抵消；条件会在下面化成代数方程。

把式 (2.1.18) 代入 (2.1.17)，两边消去公因子 $a\sin(\omega t+\theta)$（再取负号），并记 $\lambda=\omega^2$，得

$$
K\boldsymbol\varphi=\lambda M\boldsymbol\varphi\tag{2.1.19}
$$

这就是线性振动系统的**广义本征方程**。$\boldsymbol\varphi$ 称**本征向量**，$\lambda$ 称**本征值**，$(\boldsymbol\varphi,\lambda)$ 称**本征对**。注意 $\lambda=\omega^2$ 的量纲是 1/s²，$\omega$ 是固有角频率。

式 (2.1.19) 有两个常用的等价变形：

- 若 $M^{-1}$ 存在，两边左乘 $M^{-1}$，得 $M^{-1}K\boldsymbol\varphi=\lambda\boldsymbol\varphi$，这是**标准本征方程**。
- 若 $K$ 非奇异（无刚体模态），两边左乘 $K^{-1}$，得 $\lambda^{-1}\boldsymbol\varphi=FM\boldsymbol\varphi=D\boldsymbol\varphi$，这是另一种标准形式，本征值变成 $1/\omega^2$。**注意这里用的正是动力矩阵 $D$**，它在一般情况下不对称，但本征值仍为实数、非负（因为 $M$、$K$ 对称且 $M$ 正定）。

### 用 Cholesky 分解化成标准本征方程

之所以要费力气做这个变换，原文给了两个理由：有些算法只适用于标准本征方程；而且标准本征方程的解的性质（例如本征向量的正交性）可以直接借用过来，证明广义问题的解也有类似性质。

若 $M$ **对称正定**，可作 Cholesky 分解

$$
M=LL^{\mathrm T}\tag{2.1.20}
$$

$L$ 是对角线元素为正的下三角矩阵。引入新向量 $\tilde{\boldsymbol\varphi}=L^{\mathrm T}\boldsymbol\varphi$，代入式 (2.1.19) 并在两边左乘 $L^{-1}$，得

$$
\tilde K\tilde{\boldsymbol\varphi}=\lambda\tilde{\boldsymbol\varphi},\qquad
\tilde K=L^{-1}KL^{-\mathrm T}\tag{2.1.21}
$$

$\tilde K$ 是 $K$ 的**合同变换**矩阵，且仍然对称。这一步的物理含义可以这样理解：$M$ 正定意味着可以用它定义一种“加权内积”，Cholesky 分解相当于先把坐标“拉直”成标准欧氏度量，于是广义问题变成普通的对称矩阵本征问题。**前提是 $M$ 正定**——对一般的机械系统，动能正定，这个条件通常满足；若模型里含有冗余坐标或纯约束，就可能不满足。

---

## 特征方程：固有频率从哪里来

把式 (2.1.19) 移项写成齐次线性代数方程组

$$
(K-\lambda M)\boldsymbol\varphi=\boldsymbol 0\tag{2.1.22}
$$

要它有**非零解**（$\boldsymbol\varphi=\boldsymbol 0$ 对应系统根本不动，没有意义），系数矩阵必须奇异，即

$$
p(\lambda)=\det(K-\lambda M)=0\tag{2.1.23}
$$

这就是**频率方程**（也称本征方程）。它是关于 $\lambda$ 的 $n$ 次代数方程，也是关于 $\omega$ 的 $2n$ 次代数方程；解出 $\lambda_j$ 后取 $\omega_j=\sqrt{\lambda_j}$，$j=1,2,\cdots,n$。

习惯上把固有频率从小到大排列：

$$
\omega_1\leqslant\omega_2\leqslant\cdots\leqslant\omega_n\tag{2.1.24}
$$

$\omega_1$ 称**第一阶固有频率**或**基频**。原文特别提醒：非零基频对结构设计非常重要（工程上关心结构会不会被低频激励“顶”起来），这句话只是一个提示，具体判据不属本片段。

关于根的取值范围，原文的依据是：一般情形下 $K$ 是**半正定**对称矩阵（$\det K=0$ 允许，对应刚体模态），$M$ 是**正定**对称矩阵（$\det M>0$，动能不能为零），因此**固有频率大于等于零**。$\omega_j=0$ 对应刚体运动（系统整体平移或转动，弹簧不变形，无恢复力）。

顺便回答一个初学者常见疑问：$n$ 自由度系统就恰好有 $n$ 个固有频率，不多不少。原因是 $n$ 次多项式恰有 $n$ 个根（计重数），而“重根”就是后面要讨论的**重频**情形。

---

## 固有振型与主振动

把某个 $\lambda_j$ 代回式 (2.1.22)，解出的非零向量 $\boldsymbol\varphi_j$ 就是与 $\omega_j$ 对应的**第 $j$ 阶固有振型**（也称主振型、模态向量）。它的物理意义要说得准确：**振型给出的是各坐标振幅的相对大小与正负号，不是绝对大小**。因为齐次方程只定方向不定长度，$\boldsymbol\varphi_j$ 乘任何非零常数仍是解——这一点后面讲归一化时要用。

把 $(\omega_j,\boldsymbol\varphi_j)$ 合起来称**第 $j$ 阶固有模态**，它是无阻尼系统的固有特性。代回试解得

$$
\boldsymbol x_j=a_j\boldsymbol\varphi_j\sin(\omega_j t+\theta_j)\tag{2.1.25}
$$

这就是第 $j$ 阶**主振动**（模态振动、固有振动）。它有两个要点：

1. **频率**是 $\omega_j$，**振型**是 $\boldsymbol\varphi_j$；
2. 在同一阶主振动中，各坐标的相位只差 $0$ 或 $\pi$——$\varphi_j$ 的两个分量同号则同相，异号则反相。所以各质点**同时经过平衡位置、同时达到幅值**。这正是“同步运动”假设的几何含义。

按常微分方程理论（线性齐次方程解的叠加性），通解是各阶主振动的叠加：

$$
\boldsymbol x=\sum_{j=1}^{n}\boldsymbol x_j=\sum_{j=1}^{n}a_j\boldsymbol\varphi_j\sin(\omega_jt+\theta_j)
=\sum_{j=1}^{n}\boldsymbol\varphi_j\left(A_j\cos\omega_jt+B_j\sin\omega_jt\right)\tag{2.1.26}
$$

其中 $2n$ 个积分常数（$a_j,\theta_j$ 或 $A_j,B_j$）由 $2n$ 个初始条件确定：

$$
\boldsymbol x(0)=\boldsymbol x_0,\qquad \dot{\boldsymbol x}(0)=\dot{\boldsymbol x}_0\tag{2.1.27}
$$

需要强调：叠加原理成立的前提是**线性**。$M$、$K$ 为常数矩阵保证系统线性定常；一旦出现非线性（大变形、间隙、干摩擦），式 (2.1.26) 不再成立。

---

## 振型的正交性：本片段最重要的一条性质

### 证明的思路

要解决的问题是：式 (2.1.26) 里那些常数怎么定？如果直接把初始条件代入，会得到一个 $n$ 元耦合方程组，很麻烦。正交性把这个问题变成 $n$ 个独立的一元方程。

证明只用三步：**代方程、前乘、相减**。

因 $(\boldsymbol\varphi_j,\omega_j)$ 是解，故

$$
K\boldsymbol\varphi_j=\omega_j^2M\boldsymbol\varphi_j\tag{2.1.28}
$$

两边左乘 $\boldsymbol\varphi_i^{\mathrm T}$：

$$
\boldsymbol\varphi_i^{\mathrm T}K\boldsymbol\varphi_j=\omega_j^2\boldsymbol\varphi_i^{\mathrm T}M\boldsymbol\varphi_j\tag{2.1.29}
$$

再把 $(\boldsymbol\varphi_i,\omega_i)$ 代入并左乘 $\boldsymbol\varphi_j^{\mathrm T}$：

$$
\boldsymbol\varphi_j^{\mathrm T}K\boldsymbol\varphi_i=\omega_i^2\boldsymbol\varphi_j^{\mathrm T}M\boldsymbol\varphi_i\tag{2.1.30}
$$

由于 $M$、$K$ 是实对称矩阵，把式 (2.1.30) 两端同时转置，利用 $(K)^{\mathrm T}=K$、$(M)^{\mathrm T}=M$ 得

$$
\boldsymbol\varphi_i^{\mathrm T}K\boldsymbol\varphi_j=\omega_i^2\boldsymbol\varphi_i^{\mathrm T}M\boldsymbol\varphi_j\tag{2.1.31}
$$

将式 (2.1.29) 与式 (2.1.31) 左右两端对应相减，左边相同项抵消，得

$$
\left(\omega_j^2-\omega_i^2\right)\boldsymbol\varphi_i^{\mathrm T}M\boldsymbol\varphi_j=0\tag{2.1.32}
$$

到这里关键出现：只要 $\omega_i\neq\omega_j$，括号不为零，就只能是 $\boldsymbol\varphi_i^{\mathrm T}M\boldsymbol\varphi_j=0$。于是当 $i\neq j$ 且**系统没有重频**时，

$$
\boldsymbol\varphi_i^{\mathrm T}M\boldsymbol\varphi_j=0\tag{2.1.33}
$$

这是固有振型关于**质量矩阵**的正交性。把它代回式 (2.1.29) 右端为零，立即得到

$$
\boldsymbol\varphi_i^{\mathrm T}K\boldsymbol\varphi_j=0\tag{2.1.34}
$$

这是固有振型关于**刚度矩阵**的正交性。

这里必须交代适用条件：

- 前提是 $M$、$K$ 为**实对称**矩阵（线性、保守、无阻尼系统满足）。若存在非比例阻尼或陀螺项使矩阵失去对称性，式 (2.1.33)、式 (2.1.34) 的简单形式不再成立，需改用复模态的双正交关系（不在本片段范围）。
- $\omega_i\neq\omega_j$，即**无重频**。若两阶频率相同，式 (2.1.32) 恒成立、推不出任何结论——这个证明方法在重频时失效。
- 但结论本身在重频时仍可挽救：原文指出，利用线性代数中的 **Schur 定理**可证明，只要 $M$ 正定对称、$K$ 半正定对称，与重频对应的振型也总可以取成彼此正交的。也就是说，重频时振型的**方向不唯一**（重频子空间里任意一组基都行），但总能选出一组正交基；这是“重频时振型不唯一”的准确含义，并不表示正交性失效。
- 另外，$K$ 半正定意味着可能存在 $\omega=0$ 的刚体模态，式 (2.1.33)、(2.1.34) 同样适用于弹性模态与刚体模态之间、以及刚体模态彼此之间的正交关系。

### 模态质量与模态刚度：对角线上的两个量

当 $i=j$ 时，$\boldsymbol\varphi_j^{\mathrm T}M\boldsymbol\varphi_j$ 与 $\boldsymbol\varphi_j^{\mathrm T}K\boldsymbol\varphi_j$ 都不为零（$M$ 正定、$\boldsymbol\varphi_j\neq\boldsymbol 0$），于是定义

$$
M_{\mathrm p j}=\boldsymbol\varphi_j^{\mathrm T}M\boldsymbol\varphi_j,\qquad
K_{\mathrm p j}=\boldsymbol\varphi_j^{\mathrm T}K\boldsymbol\varphi_j\tag{2.1.35-36}
$$

下标 $\mathrm p$ 表示主坐标（principal coordinate）。由式 (2.1.29) 立刻得到

$$
\omega_j=\sqrt{\frac{K_{\mathrm p j}}{M_{\mathrm p j}}}\tag{2.1.37}
$$

这个式子的意义在于对应关系：**它与单自由度系统 $\omega_0=\sqrt{k/m}$ 完全同形**，$M_{\mathrm p j}$ 相当于质量 $m$（单位 kg 或 kg·m²），$K_{\mathrm p j}$ 相当于刚度 $k$（单位 N/m 或 N·m/rad）。因此第 $j$ 阶模态可以看成“一个等效的单自由度系统”，其固有频率就是 $\omega_j$。这是模态分析最核心的直觉。

---

## 模态矩阵与坐标变换：把耦合方程拆开

### 振型矩阵

把 $n$ 阶振型按列排成矩阵

$$
\varPhi=[\boldsymbol\varphi_1\ \boldsymbol\varphi_2\ \cdots\ \boldsymbol\varphi_n]=
\begin{bmatrix}
\varphi_{11}&\varphi_{12}&\cdots&\varphi_{1n}\\
\varphi_{21}&\varphi_{22}&\cdots&\varphi_{2n}\\
\vdots& &\ddots&\vdots\\
\varphi_{n1}&\varphi_{n2}&\cdots&\varphi_{nn}
\end{bmatrix}\tag{2.1.38}
$$

称**振型矩阵**或**模态矩阵**，每行对应一个物理坐标，每列对应一阶模态。由正交性可推出 $n$ 个振型线性无关，因此 $\varPhi$ **满秩**、可逆，$n$ 个振型构成 $n$ 维向量空间的一组**正交基**（这里的“正交”是相对 $M$ 或 $K$ 的加权正交，不是普通欧氏内积）。

### 坐标变换

既然是基，任意位移向量 $\boldsymbol x$ 都能用它线性表示：

$$
\boldsymbol x=\sum_{j=1}^{n}q_j\boldsymbol\varphi_j=\varPhi\boldsymbol q\tag{2.1.39}
$$

$\boldsymbol q^{\mathrm T}=[q_1\ \cdots\ q_n]$ 是新的广义坐标列向量。这一步把**物理坐标** $\boldsymbol x$（位移，物理意义明确）换成**模态坐标** $\boldsymbol q$（系数，与振型配对）。

把这式代入式 (2.1.17)，两边左乘 $\varPhi^{\mathrm T}$：

$$
M_{\mathrm p}\ddot{\boldsymbol q}+K_{\mathrm p}\boldsymbol q=\boldsymbol 0\tag{2.1.40}
$$

其中

$$
M_{\mathrm p}=\varPhi^{\mathrm T}M\varPhi,\qquad K_{\mathrm p}=\varPhi^{\mathrm T}K\varPhi\tag{2.1.41}
$$

由正交性，$M_{\mathrm p}=\mathrm{diag}(M_{\mathrm p j})$、$K_{\mathrm p}=\mathrm{diag}(K_{\mathrm p j})$ **都是对角矩阵**。这就是全部目的：**原本耦合的方程组被拆成 $n$ 个互不相干的方程**：

$$
\ddot q_j+\omega_j^2q_j=0\qquad (j=1,2,\cdots,n)\tag{2.1.42}
$$

每个都按第一章的单自由度无阻尼自由振动求解：

$$
q_j=A_j\cos\omega_jt+B_j\sin\omega_jt\tag{2.1.43}
$$

而 $q_j\boldsymbol\varphi_j$ 正是第 $j$ 阶主振动。原文特别注明：受迫振动情形下 $q_j$ 的形式不同（要加特解），见后续章节；本片段只处理自由振动。

术语对照如下（同一件事的不同叫法，读文献时要知道它们等价）：

| 记号 | 名称 |
|---|---|
| $\boldsymbol q$ | 主坐标 / 模态坐标（位移） |
| $M_{\mathrm p}$ | 主（模态、广义）质量矩阵 |
| $K_{\mathrm p}$ | 主（模态、广义）刚度矩阵 |
| $M_{\mathrm p j}$ | 第 $j$ 阶模态质量 |
| $K_{\mathrm p j}$ | 第 $j$ 阶模态刚度 |

### 正交性的物理意义：能量按模态分配

原文用一个很漂亮的方式解释正交性。对线性定常系统，

$$
T=\frac12\dot{\boldsymbol x}^{\mathrm T}M\dot{\boldsymbol x},\qquad V=\frac12\boldsymbol x^{\mathrm T}K\boldsymbol x\tag{2.1.44}
$$

代入 $\boldsymbol x=\varPhi\boldsymbol q$ 并用正交性，交叉项全部消失：

$$
T=\frac12\dot{\boldsymbol q}^{\mathrm T}M_{\mathrm p}\dot{\boldsymbol q}=\frac12\sum_{j=1}^{n}M_{\mathrm p j}\dot q_j^2,\qquad
V=\frac12\boldsymbol q^{\mathrm T}K_{\mathrm p}\boldsymbol q=\frac12\sum_{j=1}^{n}K_{\mathrm p j}q_j^2\tag{2.1.45}
$$

于是得到两句话：系统的动能等于各阶主振动动能之和，势能等于各阶主振动势能之和；在保守系统自由振动中，**每一阶主振动的动能与势能之和各自保持不变，各阶之间不交换能量**。

这就把“正交”从一个代数巧合变成了物理事实：若某阶模态之间能交换能量，耦合就存在，解耦就不可能。另一种等价说法是：在主坐标系下建立的运动方程既无弹性耦合也无惯性耦合。**这就是模态叠加法（式 2.1.26、2.1.39）成立的理论基础。**

---

## 振型长度是任意的：两种归一化

式 (2.1.19) 是齐次的，所以振型只定方向、不定长度：$\boldsymbol\varphi_j$ 乘任意非零常数仍是振型。模态质量 $M_{\mathrm p j}$、模态刚度 $K_{\mathrm p j}$ 的数值会随长度改变，但比值 $K_{\mathrm p j}/M_{\mathrm p j}=\omega_j^2$ 不变，故固有频率与归一化方式无关。为了便于比较和计算，需固定长度，原文给了两种做法。

**第一种：指定某个分量为 1。** 例如令 $\varphi_{j1}=1$，其余分量由方程确定。也可以令任意一个非零分量为 1；不同选择得到的振型，各坐标振幅的**相对大小关系不变**，只是整体比例不同。手算时常用这种，因为不必开根号。

**第二种：按模态质量归一化。** 令

$$
M_{\mathrm p j}=1\qquad(j=1,2,\cdots,n)\tag{2.1.46}
$$

即取

$$
\boldsymbol\varphi_{\mathrm N j}=\frac{1}{\sqrt{M_{\mathrm p j}}}\boldsymbol\varphi_j\tag{2.1.47}
$$

下标 $\mathrm N$ 表示归一化（normalization）。注意这里开的是“模态质量”的平方根，不是长度；因为 $\boldsymbol\varphi_j$ 乘以 $c$ 时 $M_{\mathrm p j}$ 变为 $c^2M_{\mathrm p j}$，所以要除以 $\sqrt{M_{\mathrm p j}}$ 才能让新模态质量正好为 1。

由归一化振型组成的矩阵记为 $\varPhi_{\mathrm N}$，则

$$
\varPhi_{\mathrm N}^{\mathrm T}M\varPhi_{\mathrm N}=I,\qquad
\varPhi_{\mathrm N}^{\mathrm T}K\varPhi_{\mathrm N}=\Omega\tag{2.1.48-49}
$$

$I$ 是 $n$ 维单位矩阵，$\Omega=\mathrm{diag}(\omega_j^2)$ 是对角线为各阶固有频率平方的对角矩阵。这组关系在数值计算和实验模态分析中几乎是标准配置：**用模态质量归一化后，质量矩阵变成单位阵，刚度矩阵直接给出各阶频率的平方。**

---

## 例 2.1.1：三自由度链式系统完整走一遍

本节用一个可手算的例子把 §2.1.2 的全部环节串起来。系统如图 2.1.3：三个质量均为 $m$ 的质点，用四个刚度均为 $k$ 的弹簧串成一条链，两端各接固定端。这是“链式系统”的标准模型（也是有限元一维杆离散化的原型）。

**第一步，选坐标建方程。** 取三个质点的位移 $x_1,x_2,x_3$ 为广义坐标（向下为正）。动能

$$
T=\frac12 m\left(\dot x_1^2+\dot x_2^2+\dot x_3^2\right)
$$

势能逐段弹簧相加，注意相邻质点之间的相对位移：

$$
V=\frac12 kx_1^2+\frac12 k(x_2-x_1)^2+\frac12 k(x_3-x_2)^2+\frac12 kx_3^2
$$

代入拉格朗日方程，得 $M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0$，其中

$$
M=m\begin{bmatrix}1&0&0\\0&1&0\\0&0&1\end{bmatrix},\qquad
K=k\begin{bmatrix}2&-1&0\\-1&2&-1\\0&-1&2\end{bmatrix}
$$

读这个 $K$：对角线是“该质点连接的所有弹簧刚度之和”（两端质点各接 2 根弹簧，所以是 $2k$），非对角元是“相邻质点之间那根弹簧刚度的负值”（$i\neq j$）。这个规律对所有链式系统成立。

**第二步，写本征方程。** 由式 (2.1.22)：

$$
\begin{bmatrix}2k-\lambda m&-k&0\\-k&2k-\lambda m&-k\\0&-k&2k-\lambda m\end{bmatrix}
\begin{bmatrix}\varphi_1\\\varphi_2\\\varphi_3\end{bmatrix}=\begin{bmatrix}0\\0\\0\end{bmatrix}
$$

**第三步，令行列式为零解频率。** 令 $\mu=2k-\lambda m$，行列式为 $\mu^3-2k^2\mu=0$，解出三个本征值：

$$
\lambda_1=(2-\sqrt2)\frac{k}{m},\qquad
\lambda_2=\frac{2k}{m},\qquad
\lambda_3=(2+\sqrt2)\frac{k}{m}
$$

对应固有频率（均已升序排列）：

$$
\omega_1=\sqrt{(2-\sqrt2)\frac{k}{m}},\quad
\omega_2=\sqrt{\frac{2k}{m}},\quad
\omega_3=\sqrt{(2+\sqrt2)\frac{k}{m}}
$$

用数值感受一下：$\omega_1\approx0.765\sqrt{k/m}$，$\omega_3\approx1.848\sqrt{k/m}$。注意 $\omega_1$ 比单个质点-弹簧系统的 $\sqrt{k/m}$ 还小——整体链式系统的最低频率比单个单元更低，这是“分布系统柔度更大”的直观体现。

**第四步，代回求振型。** 用 $\lambda_1$ 代入并令 $\varphi_{11}=1$，可解出 $\varphi_{21}=\sqrt2$、$\varphi_{31}=1$，即

$$
\boldsymbol\varphi_1^{\mathrm T}=\begin{bmatrix}1&\sqrt2&1\end{bmatrix}
$$

同法（分别用 $\lambda_2$、$\lambda_3$，均令首分量为 1）：

$$
\boldsymbol\varphi_2^{\mathrm T}=\begin{bmatrix}1&0&-1\end{bmatrix},\qquad
\boldsymbol\varphi_3^{\mathrm T}=\begin{bmatrix}1&-\sqrt2&1\end{bmatrix}
$$

可以自行验证正交性：例如 $\boldsymbol\varphi_1^{\mathrm T}M\boldsymbol\varphi_2=m(1\cdot1+\sqrt2\cdot0+1\cdot(-1))=0$，确为零。

**第五步，算模态质量并归一化。** 因为 $M=mI$，

$$
M_{\mathrm p1}=4m,\qquad M_{\mathrm p2}=2m,\qquad M_{\mathrm p3}=4m
$$

注意三阶模态质量不同，尽管三个质点质量相同——模态质量不是“总质量”，而是按振型加权后的“等效质量”：振型中分量大的坐标贡献大。按式 (2.1.47) 归一化：

$$
\boldsymbol\varphi_{1\mathrm N}^{\mathrm T}=\frac{1}{\sqrt m}\begin{bmatrix}0.5&0.707&0.5\end{bmatrix}
$$

$$
\boldsymbol\varphi_{2\mathrm N}^{\mathrm T}=\frac{1}{\sqrt m}\begin{bmatrix}0.707&0&-0.707\end{bmatrix}
$$

$$
\boldsymbol\varphi_{3\mathrm N}^{\mathrm T}=\frac{1}{\sqrt m}\begin{bmatrix}0.5&-0.707&0.5\end{bmatrix}
$$

**第六步，写主振动并读物理图像。** 由式 (2.1.25)，三阶主振动分别为

$$
\boldsymbol x_1=a_1\begin{bmatrix}1\\\sqrt2\\1\end{bmatrix}\sin(\omega_1t+\theta_1),\quad
\boldsymbol x_2=a_2\begin{bmatrix}1\\0\\-1\end{bmatrix}\sin(\omega_2t+\theta_2),\quad
\boldsymbol x_3=a_3\begin{bmatrix}1\\-\sqrt2\\1\end{bmatrix}\sin(\omega_3t+\theta_3)
$$

把“振型分量的正负号”翻译成运动图像（$\sin=0$ 是平衡位置，$\sin=\pm1$ 是幅值位置）：

- **第一阶**：三个分量同号，三质点**同相**运动，振幅连线不穿过平衡轴，**零个节点**。这是最“软”的变形模式，频率最低。
- **第二阶**：$\varphi_{12}=1$、$\varphi_{32}=-1$ 符号相反，质点 1 与 3 **反相**运动（相位差 $\pi$），而质点 2 的振型分量为零——**质点 2 始终不动**。振幅连线与平衡轴有一个交点，称**节点**（不动点）。这一阶的节点恰好落在中间质点上。
- **第三阶**：质点 1 与 3 同相，质点 2 与它们**反相**，振幅连线穿过平衡轴两次，**两个节点**。

由此可总结出一条规律：链式系统振型的节点数随阶数增加而增加，第一阶 0 个节点，第 $j$ 阶 $j-1$ 个节点；节点处振型分量为零，该质点不动。这条规律（节点数递增）在连续系统里对应 Sturm 判别法，本片段只在一维链式情形给出了直观图像，不能无条件推广到一般多自由度系统。

---

![三自由度链式系统的三阶振型](images/ch2_chain_modes.png)

## 几个容易混淆的地方

**（1）固有频率 vs 固有振型。** $\omega_j$ 是一个数（rad/s），描述“振得多快”；$\boldsymbol\varphi_j$ 是一个向量，描述“各坐标振幅的比值和正负号”，不含绝对大小、不含时间。两者合称固有模态，必须成对出现。单自由度时振型只是标量 1，所以容易忽略它的存在；$n$ 自由度时振型才显露出来。

**（2）耦合 vs 坐标选择。** 惯性耦合、弹性耦合的有无，取决于广义坐标的选取，**不是系统的固有属性**（翼段以弯心为原点只有惯性耦合，以质心为原点只有弹性耦合）。只有“主坐标/模态坐标”下二者同时消失，而那组坐标由振型给出，是与系统固有的。因此“系统是否耦合”这种说法本身不严谨，应说“在这个坐标系下是否耦合”。

**（3）重频时振型不唯一。** 无重频时，每个 $\lambda_j$ 对应的振型只差一个常数因子，方向唯一；有重频时（如对称结构），重根对应一个子空间，子空间内任意一组基都是合法振型，方向不唯一，但总能选成正交的一组。原文用 Schur 定理保证这一点，同时也说明式 (2.1.32) 那条证明路径在重频时走不通——两者并不矛盾。

**（4）柔度矩阵与刚度矩阵互逆的条件。** $F=K^{-1}$ 只在 $K$ 非奇异时成立；系统存在刚体自由度时 $K$ 奇异、$F$ 根本不存在（施力产生刚体位移，弹性位移不确定）。所以式 (2.1.3) 的刚度形式是普遍可用的，式 (2.1.10) 的柔度形式要有前提。

**（5）正交性、解耦、叠加的共同前提。** 统一列在这里：**线性、定常、无阻尼、自由振动（或至少无阻尼受迫）、$M$ 正定对称、$K$ 半正定对称**。超出这套前提，具体地：有非比例阻尼时 $M$、$K$、$C$ 不能同时对角化，需用复模态双正交性；有陀螺项或非保守力时矩阵失去对称性，实模态正交性不再成立；非线性系统叠加原理失效，式 (2.1.26) 与式 (2.1.39) 都不能用。

**（6）振型长度与物理结论的关系。** 归一化方式只改变 $M_{\mathrm p j}$、$K_{\mathrm p j}$ 的数值，不改变 $\omega_j$、不改变各坐标振幅比、不改变节点位置。所以只要前后一致，用哪种归一化都对；混用则会算错。

---

## 这段原文的结论链

把整段的逻辑压缩成一条链，便于回忆：

1. 先数自由度、选广义坐标——这决定了后面矩阵的“长相”；
2. 牛顿、柔度影响系数、拉格朗日三条路都能得到 $M\ddot{\boldsymbol x}+K\boldsymbol x=\boldsymbol 0$，选择只看方便程度；
3. 耦合是坐标造成的，于是追问“能否找到使 $M$、$K$ 同时对角的坐标”；
4. 假设同步运动 $\boldsymbol x=a\boldsymbol\varphi\sin(\omega t+\theta)$，方程化为广义本征问题 $K\boldsymbol\varphi=\lambda M\boldsymbol\varphi$；
5. 令 $\det(K-\lambda M)=0$ 得 $n$ 个 $\omega_j$，代回得 $n$ 个 $\boldsymbol\varphi_j$；
6. 振型关于 $M$、$K$ 正交（前提：$M$、$K$ 实对称、无重频；重频靠 Schur 定理补救），由此定义模态质量与模态刚度，且 $\omega_j^2=K_{\mathrm p j}/M_{\mathrm p j}$；
7. 以振型为基作坐标变换 $\boldsymbol x=\varPhi\boldsymbol q$，方程组解耦成 $n$ 个单自由度方程——这就是模态叠加法的依据；
8. 正交性的物理含义是各阶模态之间不交换能量；振型长度任意，用“首分量为 1”或“模态质量归一化”固定。

## §2.1.3 为什么可以把多个自由度的振动“拆成”n 个单自由度

这一段要解决的问题很具体：在前面已经证明“换坐标可以消除弹性耦合或惯性耦合，但不改变系统固有特性”之后，如何利用这一点把多自由度系统的自由振动响应真正算出来。

先把这一段反复使用的几个记号交代清楚。$\boldsymbol{x}$ 是物理坐标列向量（各质点的位移或各圆盘的转角，单位 m 或 rad）；$M$、$K$ 分别是质量矩阵和刚度矩阵（对称，$M$ 正定）；$\varphi_j$ 是第 $j$ 阶固有振型（无量纲或按某种归一化取值的列向量）；$\omega_j$ 是第 $j$ 阶固有角频率（rad/s）；$q_j$ 是第 $j$ 个主坐标（也叫模态坐标），它的量纲由 $\boldsymbol{x}=\sum_j\varphi_j q_j$ 反推，与物理位移同量纲除以振型量纲；$M_{\mathrm{p}j}=\varphi_j^{\mathrm T}M\varphi_j$ 叫**模态质量**（主质量，单位 kg 或 kg·m²），$K_{\mathrm{p}j}=\varphi_j^{\mathrm T}K\varphi_j=\omega_j^2M_{\mathrm{p}j}$ 叫**模态刚度**（主刚度）。下标 p 表示“principal（主）”。

关键的一步是：在由振型拼成的坐标变换 $\boldsymbol{x}=\sum_j\varphi_j q_j$ 之下，$M_{\mathrm p}$ 和 $K_{\mathrm p}$ 都成为对角矩阵。对角意味着第 $j$ 个方程里只出现 $q_j$，不再出现别的 $q_i$，于是

$$M_{\mathrm{p}j}\ddot q_j+K_{\mathrm{p}j}q_j=0$$

这正是一个单自由度无阻尼振子的方程。所以“解耦”不是技巧，而是振型正交性的直接后果：$n$ 个自由度的耦合问题被换成了 $n$ 个互不相干的单自由度问题，而总响应就是这 $n$ 个主振动之和——这就是**振型叠加法（模态叠加法）**。需要强调适用前提：这一整套做法针对的是**无阻尼、线性、定常**系统，用的是**实模态**；有阻尼且阻尼矩阵不能被振型对角化（非比例阻尼）时，需要复模态理论，本片段不涉及，这里只点一句。

## 初始条件是怎么分配到每一阶模态上的

上面把方程解耦了，但真正要算响应，还得知道每一阶主振动“参与多少”。这就是待定常数 $A_j$、$B_j$ 要做的事。由解耦后的单自由度方程，第 $j$ 阶主坐标的通解是简谐的：

$$q_j(t)=A_j\cos\omega_j t+B_j\sin\omega_j t$$

$$\boldsymbol{x}=\sum_{j=1}^{n}\varphi_j q_j=\sum_{j=1}^{n}\varphi_j\left(A_j\cos\omega_j t+B_j\sin\omega_j t\right)$$

这里 $A_j$、$B_j$ 分别是第 $j$ 阶主坐标的余弦、正弦幅值。把它们代入初始条件 $\boldsymbol{x}(0)=\boldsymbol{x}_0$、$\dot{\boldsymbol{x}}(0)=\dot{\boldsymbol{x}}_0$，得到两个向量方程：

$$\boldsymbol{x}_0=\sum_{j=1}^{n}\varphi_j A_j,\qquad \dot{\boldsymbol{x}}_0=\sum_{j=1}^{n}\varphi_j B_j\omega_j$$

注意这两个式子的困难所在：未知量是 $n$ 个 $A_j$，但它们被“混”在一个向量等式里，直接看是解不开的。突破口是**固有振型关于质量矩阵的正交性** $\varphi_i^{\mathrm T}M\varphi_j=0\ (i\neq j)$。做法是用 $\varphi_i^{\mathrm T}M$（而不是 $\varphi_i^{\mathrm T}$）左乘等式两端，对第一式得

$$\varphi_i^{\mathrm T}M\boldsymbol{x}_0=\sum_{j=1}^{n}\left(\varphi_i^{\mathrm T}M\varphi_j\right)A_j$$

右边求和里，只有 $j=i$ 那一项存活，其余全被正交性消掉，剩下 $\varphi_i^{\mathrm T}M\varphi_i A_i=M_{\mathrm{p}i}A_i$。于是

$$A_j=\frac{\varphi_j^{\mathrm T}M\boldsymbol{x}_0}{M_{\mathrm{p}j}},\qquad B_j=\frac{\varphi_j^{\mathrm T}M\dot{\boldsymbol{x}}_0}{\omega_j M_{\mathrm{p}j}}$$

**这里为什么一定要用 $\varphi_i^{\mathrm T}M$ 而不是 $\varphi_i^{\mathrm T}$？** 因为振型只对 $M$（和 $K$）正交，对单位矩阵并不正交。$\varphi_i^{\mathrm T}M$ 相当于在以 $M$ 为度量的内积下做“投影”，$M$ 就是这把尺子。分子 $\varphi_j^{\mathrm T}M\boldsymbol{x}_0$ 的物理含义是初始位移在第 $j$ 阶振型方向上的 $M$ 加权投影，分母 $M_{\mathrm{p}j}$ 是归一化因子——所以 $A_j$ 本质上是“初始位移里含有多少第 $j$ 阶主振动”。

把 $A_j$、$B_j$ 代回，就得到自由振动的主坐标位移：

$$q_j(t)=\frac{1}{M_{\mathrm{p}j}}\left(\varphi_j^{\mathrm T}M\boldsymbol{x}_0\cos\omega_j t+\frac{\varphi_j^{\mathrm T}M\dot{\boldsymbol{x}}_0}{\omega_j}\sin\omega_j t\right)$$

以及最终的物理坐标响应：

$$\boldsymbol{x}=\sum_{j=1}^{n}\frac{\varphi_j}{M_{\mathrm{p}j}}\left(\varphi_j^{\mathrm T}M\boldsymbol{x}_0\cos\omega_j t+\frac{\varphi_j^{\mathrm T}M\dot{\boldsymbol{x}}_0}{\omega_j}\sin\omega_j t\right)$$

主坐标速度 $\dot q_j$、加速度 $\ddot q_j$ 只需对 $q_j(t)$ 求一阶、二阶时间导数。至此，整个算法可以归纳成三步：**第一步**解广义本征方程 $(K-\omega^2M)\varphi=\boldsymbol 0$，得全部 $\omega_j$ 和 $\varphi_j$；**第二步**用上面的投影公式，由初始条件定出各阶 $q_j(t)$；**第三步**按 $\boldsymbol{x}=\sum_j\varphi_j q_j$ 叠加回物理坐标。原文特别注明，第三步的表达式对刚体运动同样适用（见下一节零频）。

## 三个必须分清的特殊情形

**情形一：初始条件恰好是某一阶振型。** 若 $\boldsymbol{x}_0=a\varphi_i$（$a$ 为常数）且 $\dot{\boldsymbol{x}}_0=\boldsymbol 0$，代入后只有第 $i$ 阶的 $A_i\neq0$，结果

$$\boldsymbol{x}=a\varphi_i\cos\omega_i t$$

系统只做第 $i$ 阶简谐主振动。物理图像很清楚：把系统按某个振型“摆好”再松手，它就以该阶固有频率整体同步地上下（或来回）运动，各坐标同相或反相，绝不会跑到别的振型上去。这是振型正交性最直观的体现。

**情形二：某一阶固有频率为零。** 此时 $K_{\mathrm{p}j}=M_{\mathrm{p}j}\omega_j^2=0$，主坐标方程退化为 $\ddot q_j=0$。若直接把 $\omega_j=0$ 代进 $q_j(t)$ 的表达式会出现 $0/0$，需要用洛必达法则取极限，得

$$q_j(t)=\frac{1}{M_{\mathrm{p}j}}\left(\varphi_j^{\mathrm T}M\boldsymbol{x}_0+\varphi_j^{\mathrm T}M\dot{\boldsymbol{x}}_0\, t\right)$$

它**不是振动位移，而是随时间不断增大的刚体位移**（$t$ 的一次项）。从能量看也很自然：该阶模态刚度为零，对应势能 $K_{\mathrm{p}j}q_j^2/2=0$；模态速度恒为 $b_j$，动能 $M_{\mathrm{p}j}\dot q_j^2/2=M_{\mathrm{p}j}b_j^2/2$ 是常数。零频的详细讨论放到 §2.1.4。

**情形三：叠加结果是不是周期运动？** 虽然每一阶主振动都是简谐的，但和未必周期。判据是各阶频率是否“可通约”：若存在有理数 $c_1,c_2,\cdots,c_n$ 使

$$c_1\omega_1=c_2\omega_2=\cdots=c_n\omega_n$$

则叠加结果是周期振动；否则非周期。一般情形下固有频率之间不存在这样的有理公因数，所以**多自由度无阻尼系统的自由振动通常是非周期的一般运动**，而不是周期振动。这一点很容易被“无阻尼就一定是简谐”的印象误导。

## 例 2.1.2 走一遍：模态坐标就是“参与因子”

三自由度链式系统（三个质量 $m$，相邻刚度 $k$）的 $M=mI$，

$$K=k\begin{bmatrix}2&-1&0\\-1&2&-1\\0&-1&2\end{bmatrix}$$

固有频率与振型为

$$\omega_1=\sqrt{(2-\sqrt2)\tfrac{k}{m}},\quad \omega_2=\sqrt{\tfrac{2k}{m}},\quad \omega_3=\sqrt{(2+\sqrt2)\tfrac{k}{m}}$$

$$\varphi_1^{\mathrm T}=[1\ \ \sqrt2\ \ 1],\quad \varphi_2^{\mathrm T}=[1\ \ 0\ \ -1],\quad \varphi_3^{\mathrm T}=[1\ \ -\sqrt2\ \ 1]$$

模态质量分别是 $4m,\,2m,\,4m$（注意第二阶振型“能量”最小）。初始条件 $\boldsymbol{x}_0^{\mathrm T}=[0\ 1\ 0]$、$\dot{\boldsymbol{x}}_0=\boldsymbol 0$。因为 $M=mI$，投影简化为与 $\boldsymbol{x}_0$ 的加权求和：$\varphi_1^{\mathrm T}M\boldsymbol{x}_0=\sqrt2 m$，$\varphi_2^{\mathrm T}M\boldsymbol{x}_0=0$，$\varphi_3^{\mathrm T}M\boldsymbol{x}_0=-\sqrt2 m$。于是

$$A_1=\frac{\sqrt2}{4},\qquad A_2=0,\qquad A_3=-\frac{\sqrt2}{4},\qquad B_1=B_2=B_3=0$$

主坐标响应为 $q_1=\frac{\sqrt2}{4}\cos\omega_1t$、$q_2=0$、$q_3=-\frac{\sqrt2}{4}\cos\omega_3t$，叠加得

$$\boldsymbol{x}=\varphi_1q_1+\varphi_3q_3=\begin{bmatrix}\frac{\sqrt2}{4}(\cos\omega_1t-\cos\omega_3t)\\[2pt]\frac12(\cos\omega_1t+\cos\omega_3t)\\[2pt]\frac{\sqrt2}{4}(\cos\omega_1t-\cos\omega_3t)\end{bmatrix}$$

三个现象值得记住：

1. **中间质量被“跳过”了**。$A_2=0$ 不是巧合：初始位移 $[0\ 1\ 0]$ 与 $\varphi_2$ 关于 $M$ 正交（$\varphi_2^{\mathrm T}M\boldsymbol{x}_0=0$），即初始扰动里不含第二阶成分。反过来，这也给出了一个测量思路：想让某阶模态“不激发”，就让初始条件与它正交。
2. **对称的初始条件只激发对称的振型**。本例的 $\boldsymbol{x}_0=[0\ 1\ 0]$ 关于中间质量对称，只与对称振型 $\varphi_1$、$\varphi_3$ 耦合，所以 $\varphi_2$ 不参与；若把初始条件换成反对称的（例如 $[1\ 0\ -1]$），则只会激发 $\varphi_2$。这是“初始条件与某阶振型正交，就不激发该阶模态”的直接体现。
3. **对称条件下两端质量同步**。由于 $\boldsymbol{x}_0$ 对称、$M=mI$，响应始终满足 $x_1=x_3$；这不是任意初始条件都成立的普遍结论，而是本例对称性带来的。

原例还给出两条一般结论。其一，在任一主振动 $q_j\varphi_j$ 中，各坐标以同一频率 $\omega_j$ 做单相简谐振动，彼此或同相或反相（这是实模态的定义性特征）；并且由正交性可反解出

$$q_j=\frac{\varphi_j^{\mathrm T}M\boldsymbol{x}}{M_{\mathrm{p}j}}$$

说明 $q_j$ 直接度量了“当前响应里第 $j$ 阶主振动占多大分量”。其二就是上一节的周期判据。

## 重频：振型不唯一，但总能挑出一组正交的

前面所有推导都建立在 $\varphi_i^{\mathrm T}M\varphi_j=0\ (i\neq j)$ 上。这里要交代一个前提：**正交性的证明是在系统没有重频的前提下做的**。而重频系统非常普遍，比如对称板壳的自由振动。

当出现 $r$ 重固有频率 $\omega_1=\cdots=\omega_r$ 时，对应的振型向量 $\varphi_1,\cdots,\varphi_r$ 是某个子空间里任取的基，**彼此之间不一定正交**（它们都与 $\varphi_{r+1},\cdots,\varphi_n$ 正交）。原因很直观：重频意味着对应的本征子空间维数大于 1，子空间里任何线性组合仍然是振型，所以振型本身不唯一，正交性自然不会自动成立——**“重频振型不唯一”和“振型不正交”是同一件事的两面**。

但可以补救。由线性代数的舒尔定理，广义本征方程在重频情形下仍可找到一组满足正交性的振型。原文给的做法就是在这 $r$ 维子空间里做逐次正交化，用 $\tilde\varphi$ 表示正交化后的振型：

- 第一步取 $\tilde\varphi_1=\varphi_1$；
- 第二步令 $\tilde\varphi_2=c_1\tilde\varphi_1+\varphi_2$，用 $\tilde\varphi_1^{\mathrm T}M$ 前乘并强制 $\tilde\varphi_1^{\mathrm T}M\tilde\varphi_2=0$，解出

$$c_1=-\frac{\tilde\varphi_1^{\mathrm T}M\varphi_2}{\tilde\varphi_1^{\mathrm T}M\tilde\varphi_1}$$

- 第三步令 $\tilde\varphi_3=c_2\tilde\varphi_1+c_3\tilde\varphi_2+\varphi_3$，分别用 $\tilde\varphi_1^{\mathrm T}M$、$\tilde\varphi_2^{\mathrm T}M$ 前乘并令结果为零，得

$$c_2=-\frac{\tilde\varphi_1^{\mathrm T}M\varphi_3}{\tilde\varphi_1^{\mathrm T}M\tilde\varphi_1},\qquad c_3=-\frac{\tilde\varphi_2^{\mathrm T}M\varphi_3}{\tilde\varphi_2^{\mathrm T}M\tilde\varphi_2}$$

依此类推可得到全部 $r$ 个彼此正交的振型。可以看出这就是在 $M$ 内积下的逐次正交化：每一步都是把新振型减去它在已有正交振型方向上的投影，投影系数的分母正是模态质量。

一个实用提醒：无论自己编程还是用 MATLAB，**验证振型正交性都是例行工作**，它是检验模型和算法正确性的客观标准。MATLAB 的 `eig` 给出的振型是彼此正交的，并且满足 $\varPhi^{\mathrm T}M\varPhi=I$，即各阶模态质量归一化为 1——这时上面所有公式里的 $M_{\mathrm{p}j}$ 都等于 1，可以少算一步。

## 零频：刚体模态长什么样，怎么处理

**先看零频是怎么来的。** 广义本征方程 $K\varphi=\omega^2M\varphi$ 中令 $\omega=0$，得到

$$K\varphi=\boldsymbol 0$$

这就是零频振型（刚体振型）满足的方程。要它有非零解，必须 $\det(K)=0$——这是系统存在零频的**必要条件**。进一步，零频的个数由刚度矩阵的秩决定：$\operatorname{rank}(K)=n-1$ 时零频数为 1，$\operatorname{rank}(K)=n-2$ 时为 2，依此类推。一般三维结构零频数不超过 6 个，对应 3 个刚体平移振型和 3 个刚体转动振型。也就是说，$K$ 奇异（半正定）而 $M$ 正定，是“既有刚体模态又有弹性模态”的代数标志。

**再看零频主振动是什么样。** 单零频时（$\omega_1=0$），主坐标方程是 $\ddot q_1=0$，解为 $q_1=a_1+b_1t$，其中

$$a_1=\frac{\varphi_1^{\mathrm T}M\boldsymbol{x}_0}{M_{\mathrm{p}1}},\qquad b_1=\frac{\varphi_1^{\mathrm T}M\dot{\boldsymbol{x}}_0}{M_{\mathrm{p}1}}$$

零频主振动为

$$\boldsymbol{x}_1(t)=\varphi_1q_1=\frac{\varphi_1}{M_{\mathrm{p}1}}\left[\varphi_1^{\mathrm T}M\boldsymbol{x}_0+\left(\varphi_1^{\mathrm T}M\dot{\boldsymbol{x}}_0\right)t\right]$$

$a_1$ 那一项是刚体位移的初值（整体平移或整转角），$b_1$ 那一项是匀速漂移。**虽然零频主振动不是往复运动，但它是振动系统的真解**——飞行器的动力学状态就同时包含刚体运动和弹性振动，这两部分都必须保留才算完整。物理图像：一根自由梁被抛出后整体匀速平移、同时自身弯曲振动，前者对应零频，后者对应非零频。

**处理零频的三种做法，各有前提与代价。**

1. **在模态叠加中直接剔除零频项**。只要不叠加零频主振动，响应里就只剩振动、不含刚体运动。适用前提是：你关心的本来就不是刚体运动。它不改变任何非零频率的结果。
2. **用约束条件降阶**。令位移响应与刚体振型关于 $M$ 正交：

$$\varphi_1^{\mathrm T}M\boldsymbol{x}=0$$

这个约束的物理意义是“把刚体运动成分从响应中投影掉”。具体操作是：由该约束解出各自由度之间的线性关系，把它代入动能 $T=\dot{\boldsymbol{x}}^{\mathrm T}M\dot{\boldsymbol{x}}/2$ 和势能 $V=\boldsymbol{x}^{\mathrm T}K\boldsymbol{x}/2$，再用拉格朗日方程得到降阶系统的运动方程，解出的固有频率与原系统的**非零**固有频率完全相同。若有 $r$ 个零频，就需要 $r$ 个约束

$$\varphi_j^{\mathrm T}M\boldsymbol{x}=0\qquad(j=1,\cdots,r)$$

3. **拉格朗日乘子法**。构造 $L=T-V-\lambda\varphi_1^{\mathrm T}M\boldsymbol{x}$（$\lambda$ 为拉格朗日乘子），用哈密顿变分原理得到带约束的平衡方程


$$M\ddot{\boldsymbol{x}}+K\boldsymbol{x}+\lambda M\varphi_1=\boldsymbol 0,\qquad \varphi_1^{\mathrm T}M\boldsymbol{x}=0$$

其中 $M\varphi_1$ 是标量约束函数 $\varphi_1^{\mathrm T}M\boldsymbol{x}$ 的雅可比矩阵的转置，也就是约束力方向的来源。注意未知量变成了 $n$ 个位移加 1 个乘子 $\lambda$，方程数也恰好是 $n+1$ 个，所以方程组是封闭的。若用时间积分方法求解，先把加速度（有阻尼时还有速度）用位移的差分表示，上式就化为关于 $\boldsymbol{x}$ 和 $\lambda$ 的 $n+1$ 元代数方程组。原文按平均加速度法（第 4 章 4.8.2 节）给出的递推格式是

$$\begin{bmatrix}\boldsymbol{x}_{t+\Delta t}\end{bmatrix}=\begin{bmatrix}\dfrac{4}{\Delta t^{2}}M+K & M\varphi_1\\[6pt] \varphi_1^{\mathrm T}M & 0\end{bmatrix}^{-1}\begin{bmatrix}\left(\dfrac{4}{\Delta t^{2}}M-K\right)\boldsymbol{x}_t+\dfrac{4}{\Delta t}M\dot{\boldsymbol{x}}_t-\lambda_tM\varphi_1\end{bmatrix}$$

其中 $\Delta t$ 是时间步长，下标 $t$ 的量是已知的当前时刻值，下标 $t+\Delta t$ 的量是待求的下一时刻值。严格写，左端向量还应包含 $\lambda_{t+\Delta t}$，原书式 (2.1.71) 把乘子块省略在记号外；求解时矩阵方程会同时解出 $\boldsymbol{x}_{t+\Delta t}$ 与 $\lambda_{t+\Delta t}$。右端矩阵最后一行 $\varphi_1^{\mathrm T}M$ 与 0 构成的“零块”，正是把约束 $\varphi_1^{\mathrm T}M\boldsymbol{x}_{t+\Delta t}=0$ 硬塞进方程的结果——它保证每一步的解都不含刚体成分。这条路线不需要事先解析地消去刚体模态，代价是每一步要多解一个乘子。

## 高频：为什么可以截断，截断的根据是什么

这一段要回答一个很实际的问题：既然有限自由度系统有 $n$ 阶模态，实际计算时能不能只取前几阶？

先看频率的“上界”。多自由度系统的 $M$、$K$ 都是 $n\times n$ 的，$n$ 尽管可以很大，但总是有限值，所以**固有频率虽然可以很大，却不会趋于无穷大**。无穷多阶固有频率、频率可趋于无穷大，是第 3 章连续系统（自由度无穷多）才有的性质，这一点不能混用。

再看高频模态长什么样。由广义本征方程 $K\varphi=\omega^{2}M\varphi$，当 $\omega$ 很大时 $M\varphi=K\varphi/\omega^{2}$ 趋于零，即

$$M\varphi\approx\boldsymbol 0$$

而 $M$ 通常是正定的，正定矩阵乘非零向量不可能得零向量，于是只能

$$\varphi\approx\boldsymbol 0$$

同时从主坐标方程看，$\omega_j$ 很大时对应的主坐标 $q_j$ 也近似为零。两者合起来说明：**高频主振动在响应中的贡献远小于低频主振动，甚至可以忽略不计**。物理图像是：高频模态对应系统内部元件之间剧烈的相对变形，刚度项极大、惯性项被“顶住”，在给定的初始位移或外力下很难被激起来多少振幅；低频模态则对应整体缓慢的大幅度运动，容易参与。

这就是**模态截断方法**计算响应的根据。但要如实说明它的边界：原文只给出了上述定性依据，即 $\varphi\approx0$、$q_j\approx0$，**并没有给出“取多少阶才够”的定量判据**；实际取几阶取决于关心的频段、激励的频率成分和精度要求，这是工程判断，不在本片段范围内。此外，这一论证依赖 $M$ 正定、系统线性且无阻尼（实模态），并且是从“响应幅值”角度讲的，不是说高频模态在一切问题中都可以丢——若关心局部高频响应或冲击早期波形，就不能这样截断。

## 例 2.1.3：一个含刚体模态的圆盘轴系

三个圆盘，转动惯量都是 $J$，两段轴的扭转刚度都是 $k$，转角记为 $\alpha_1,\alpha_2,\alpha_3$。取这三个转角为广义坐标，动能和势能分别为

$$T=\frac12J\left(\dot\alpha_1^2+\dot\alpha_2^2+\dot\alpha_3^2\right),\qquad V=\frac12k\left[(\alpha_1-\alpha_2)^2+(\alpha_3-\alpha_2)^2\right]$$

代入拉格朗日方程得 $M\ddot{\boldsymbol{x}}+K\boldsymbol{x}=\boldsymbol 0$，其中

$$M=J\begin{bmatrix}1&0&0\\0&1&0\\0&0&1\end{bmatrix},\qquad K=k\begin{bmatrix}1&-1&0\\-1&2&-1\\0&-1&1\end{bmatrix},\qquad \boldsymbol{x}=\begin{bmatrix}\alpha_1\\\alpha_2\\\alpha_3\end{bmatrix}$$

**第一步，解频率方程。** $\det(K-\omega^2M)=0$ 给出

$$\omega_1=0,\qquad \omega_2=\sqrt{\frac{k}{J}},\qquad \omega_3=\sqrt{\frac{3k}{J}}$$

出现零频，说明 $K$ 奇异、$\det K=0$、系统是**半正定**的，存在刚体运动模态。取各阶振型第一个分量为 1，得

$$\varphi_1=\begin{bmatrix}1\\1\\1\end{bmatrix},\qquad \varphi_2=\begin{bmatrix}1\\0\\-1\end{bmatrix},\qquad \varphi_3=\begin{bmatrix}1\\-2\\1\end{bmatrix}$$

$\varphi_1$ 三个分量全同，正是“三盘同向整体转动”的刚体模态（幅值与相位都相同）。验证正交性：例如 $\varphi_1^{\mathrm T}M\varphi_2=J(1\cdot1+1\cdot0+1\cdot(-1))=0$，$\varphi_1^{\mathrm T}M\varphi_3=J(1-2+1)=0$，$\varphi_2^{\mathrm T}M\varphi_3=J(1+0-1)=0$，关于 $K$ 的正交性同样成立。于是得到一个重要事实：**弹性振型之间、以及弹性振型与刚体振型之间，都是相互正交的**。又因 $K_{\mathrm{p}1}=\omega_1^2M_{\mathrm{p}1}=0$，刚体模态的模态刚度为零，$\ddot q_1=0$，$q_1=a_1+b_1t$，对应的主运动 $\boldsymbol{x}_1=\varphi_1(a_1+b_1t)$ 是**离开平衡位置的刚体转动，而不是在平衡位置附近的往复运动**。

**第二步，用约束降阶。** 由 $\varphi_1^{\mathrm T}M\boldsymbol{x}=0$ 得

$$\alpha_1+\alpha_2+\alpha_3=0$$

取 $\alpha_3=-(\alpha_1+\alpha_2)$ 代回 $T$、$V$，得降阶后的两个自由度系统，$M$、$K$ 分别变成

$$\bar M=J\begin{bmatrix}2&1\\1&2\end{bmatrix},\qquad \bar K=k\begin{bmatrix}2&1\\1&5\end{bmatrix},\qquad \bar{\boldsymbol{x}}=\begin{bmatrix}\alpha_1\\\alpha_2\end{bmatrix}$$

其特征值给出 $\bar\omega_1=\sqrt{k/J}$、$\bar\omega_2=\sqrt{3k/J}$——**与原系统的非零固有频率完全一致**，说明降阶只去掉了零频，没有损伤弹性模态。降阶振型为 $\bar\varphi_1=[1\ 0]^{\mathrm T}$、$\bar\varphi_2=[1\ -2]^{\mathrm T}$，把它们与约束式合起来，就还原出原来的 $\varphi_2$、$\varphi_3$。原文还指出：消去 $\alpha_3$、消去 $\alpha_2$ 或消去 $\alpha_1$，得到的降阶结果相同；本系统只有一个零频，所以只需一个约束方程。

**第三步，算动态响应。** 取 $J=1$、$k=1$，初始条件 $\boldsymbol{x}_0=[1\ 2\ 3]^{\mathrm T}$、$\dot{\boldsymbol{x}}_0=[1\ 0\ 0]^{\mathrm T}$。按振型叠加公式算出的解析解里，除 $\cos t$、$\sin t$、$\sin\sqrt3 t$ 这些简谐项外，还出现了常数项和 $t/3$ 项——后者正是刚体成分：由投影公式，$a_1=(1+2+3)/3=2$，$b_1=(1+0+0)/3=1/3$，于是 $q_1=2+t/3$，与解中的 $t/3$ 完全对应。若只要振动、不要刚体运动，就把它剔除，得到

$$\begin{bmatrix}\alpha_1\\\alpha_2\\\alpha_3\end{bmatrix}=\begin{bmatrix}-\cos t+\frac12\sin t+\frac{1}{6\sqrt3}\sin\sqrt3 t\\[3pt]-\frac{1}{3\sqrt3}\sin\sqrt3 t\\[3pt]\cos t-\frac12\sin t+\frac{1}{6\sqrt3}\sin\sqrt3 t\end{bmatrix}$$

可以检验这三式之和恒为零，说明结果确实满足约束 $\alpha_1+\alpha_2+\alpha_3=0$，即不含刚体成分。最后取时间步长 $\Delta t=(2\pi/\omega_3)/20$、$\lambda$ 初值为零，用带约束的递推格式做数值积分，得到的数值解与该解析解吻合（图 2.1.7）——这验证了“求解含约束的方程组即可去掉零频主振动”这条路线。

## 几组容易混淆的概念

| 对比项 | 各自是什么 | 适用前提 | 常见误解 |
|---|---|---|---|
| 物理坐标与主坐标 | $\boldsymbol{x}$ 是真实位移，各分量相互耦合；$q_j$ 是振型方向上的“参与量”，彼此独立 | 主坐标的存在依赖 $M$、$K$ 对称、$M$ 正定、实模态（无阻尼或比例阻尼） | 以为 $q_j$ 是某个具体质点的位移；其实 $q_j$ 由投影 $q_j=\varphi_j^{\mathrm T}M\boldsymbol{x}/M_{\mathrm{p}j}$ 定义 |
| 模态叠加与直接积分 | 叠加先解本征问题、再把响应表示成各阶主振动之和；直接积分不解本征问题，直接对 $M\ddot{\boldsymbol{x}}+K\boldsymbol{x}=\boldsymbol F$ 逐步推进 | 叠加要求线性、时不变、能用实模态解耦；直接积分无此限制，但步长受稳定性/精度约束 | 以为两者结果应“略有不同”；对线性系统且模态取全时，两者在数学上等价，差别只在计算误差与截断 |
| 重频振型不唯一与振型不正交 | 重频对应一个本征子空间，任取基都合法；任取的基一般不正交 | 正交化只在同一重频子空间内部进行，且需要 $M$ 正定 | 以为“算出来的振型必须先正交才能用”；其实正交化是对已有振型的线性重组，不改变模态质量以外的物理结论 |
| 零频与极低频 | 零频指严格 $\omega=0$、$\det K=0$、模态刚度为零，主坐标为 $a+bt$；极低频仍是往复振动 | 零频数由 $\operatorname{rank}(K)$ 决定，通常不超过 6 个 | 把“低频大振幅”当成刚体漂移；或把刚体模态当成“没有模态”而漏掉初始条件的刚体分量 |

## 这一段要能回答的问题

读到这里，应当能自己讲清以下几件事：**为什么能解耦**——因为振型关于 $M$、$K$ 正交，坐标变换后两个矩阵同时对角化，$n$ 个方程不再互相牵制；**初始条件如何落到各阶模态**——用 $\varphi_j^{\mathrm T}M$ 做投影，正交性使求和只剩一项，分母的模态质量起归一化作用，被投影掉的阶（如例 2.1.2 的第二阶）就是响应中不出现的阶；**什么条件下结论才成立**——无阻尼、线性、定常、实模态、$M$ 正定；**重频怎么办**——振型不唯一，需在重频子空间内按 $M$ 内积正交化，或用保证 $\varPhi^{\mathrm T}M\varPhi=I$ 的求解器；**零频怎么办**——它是刚体模态，主坐标为一次式，可用剔除、约束降阶或拉格朗日乘子三种方式处理，且降阶不改变非零频率；**高频为什么能截断**——$\omega$ 大时 $M\varphi\approx\boldsymbol 0$ 迫使 $\varphi\approx\boldsymbol 0$、$q_j\approx0$，贡献小，但截断阶数没有普适的定量答案。最后一点最容易漏：**即使每阶主振动都是简谐的，各阶频率一般不可通约，叠加结果通常是非周期运动**。

## §2.2 三条路径，同一个答案

原文 2.2 节开篇一句话就把任务说清了：无阻尼多自由度线性系统在任意外力 $\boldsymbol f(t)$ 作用下的受迫振动，可以用三种方法分析——**振型叠加方法**（解析方法）、**机械阻抗分析方法**（理论结合实验的方法）、**拉普拉斯变换方法**（复数域方法）。这三节其实是同一个物理问题的三种处理方式，原文最后也明确承认它们殊途同归：式 (2.2.11)、式 (2.2.25)、式 (2.2.33) 给出的结果是同一个东西。

所以读这一节的重点，并非记住三套公式，而是搞清楚三件事：**每套方法把困难集中在哪一步、各自的结论在什么前提下成立、什么时候该用哪一套**。

先把“无阻尼多自由度”这个前提讲清楚，因为它决定了后面所有结论的边界。系统有 $n$ 个自由度，质量矩阵 $\boldsymbol M$ 和刚度矩阵 $\boldsymbol K$ 都是 $n\times n$ 的实对称矩阵，**没有阻尼矩阵 $\boldsymbol C$**。正因为没有阻尼，系统不会耗散能量，振动永远不衰减，模态一定是**实模态**（振型向量 $\boldsymbol\varphi_j$ 是实向量），并且振型对 $\boldsymbol M$、$\boldsymbol K$ 都满足加权正交性。后面每一处“能解耦”“能写成 $\sum_j$”的推导，根子都在这个正交性上。

片段中反复出现、但在上一节才定义过的量，按教材定义简单回顾一下（不展开）：

| 符号 | 含义 | 单位 |
| --- | --- | --- |
| $\boldsymbol\varphi_j$ | 第 $j$ 阶固有振型（实向量） | 无量纲 |
| $\omega_j$ | 第 $j$ 阶固有角频率 | rad/s |
| $q_j$ | 第 $j$ 个主坐标（模态坐标） | 与位移同 |
| $M_{\mathrm p j}=\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol\varphi_j$ | 模态质量 | kg |
| $K_{\mathrm p j}=\boldsymbol\varphi_j^{\mathrm T}\boldsymbol K\boldsymbol\varphi_j$ | 模态刚度 | N/m |

并且恒有 $\omega_j^2=K_{\mathrm p j}/M_{\mathrm p j}$——这一点后面反复用到，它让 $\dfrac{1}{K_{\mathrm p j}(1-\bar\omega_j^2)}$ 和 $\dfrac{1}{M_{\mathrm p j}(\omega_j^2-\omega^2)}$ 这两种写法可以互换。

## 2.2.1 振型叠加：把 $n$ 个耦合方程拆成 $n$ 个单自由度问题

### 出发点：方程本身是耦合的

用达朗贝尔原理等方法，可以建立无阻尼 $n$ 自由度系统在外力作用下的振动微分方程

$$
\boldsymbol M\ddot{\boldsymbol x}+\boldsymbol K\boldsymbol x=\boldsymbol f \tag{2.2.1}
$$

这里 $\boldsymbol x$ 是 $n$ 维位移列向量，$\ddot{\boldsymbol x}$ 是加速度列向量，$\boldsymbol f^{\mathrm T}=[f_1\;f_2\;\cdots\;f_n]$ 是外力向量，$f_j$ 作用在坐标 $x_j$ 上、方向与 $x_j$ 正方向相同。注意 (2.2.1) 与自由振动方程的唯一区别就是右端多了 $\boldsymbol f$——但正因为多了这一项，方程一般**不再能逐个坐标独立求解**（$\boldsymbol K$ 的非对角元把各坐标耦合在一起）。振型叠加要解决的正是这个耦合。

### 关键一步：前乘 $\boldsymbol\Phi^{\mathrm T}$ 为什么能解耦

思路很直接：既然振型是系统的“天然坐标轴”，那就把物理坐标换成主坐标。作坐标变换 $\boldsymbol x=\boldsymbol\Phi\boldsymbol q$（即原文式 (2.1.39)），代入 (2.2.1)，再在等式两边**左乘振型矩阵的转置 $\boldsymbol\Phi^{\mathrm T}$**，得到

$$
\boldsymbol M_{\mathrm p}\ddot{\boldsymbol q}+\boldsymbol K_{\mathrm p}\boldsymbol q=\boldsymbol\Phi^{\mathrm T}\boldsymbol f \tag{2.2.2}
$$

依据就在正交性：$\boldsymbol\Phi^{\mathrm T}\boldsymbol M\boldsymbol\Phi=\boldsymbol M_{\mathrm p}$、$\boldsymbol\Phi^{\mathrm T}\boldsymbol K\boldsymbol\Phi=\boldsymbol K_{\mathrm p}$ 都是**对角矩阵**，所以左乘之后左边的耦合项全部消失；而右端 $\boldsymbol\Phi^{\mathrm T}\boldsymbol f$ 是不能消掉的——外力的信息被“分配”到了各阶模态上。这个向量称为**模态力向量**，其元素为

$$P_j=\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f$$

$P_j$ 的物理意义：第 $j$ 阶振型对实际外力分布的“投影”，也就是这个外力分布能在多大程度上激起第 $j$ 阶模态。单位是 N（力乘无量纲振型）。特别地，若外力分布恰好与某阶振型正交，$\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f=0$，那么无论这个力多大、频率多合适，都激不起第 $j$ 阶模态——这一点在判断“某个激励会激起哪些模态”时非常有用。

### 每个主坐标都是一个单自由度系统

因为 $\boldsymbol M_{\mathrm p}$、$\boldsymbol K_{\mathrm p}$ 对角，(2.2.2) 可以按行拆开：

$$
M_{\mathrm p j}\ddot q_j+K_{\mathrm p j}q_j=P_j \tag{2.2.3}
$$

原文指出它“与第 1 章单自由度系统受迫振动微分方程 (1.8.20) 在无阻尼情况下的形式完全类似，故它们的解法完全相同”。这就是振型叠加最核心的思想：**一个 $n$ 自由度问题被化成了 $n$ 个互不干扰的单自由度问题**，每个单自由度的质量是 $M_{\mathrm p j}$、刚度是 $K_{\mathrm p j}$、固有频率仍是 $\omega_j$、受到的“外力”是模态力 $P_j$。

### 解由两部分相加：初始条件与外力的激励

方程 (2.2.3) 是线性的，通解 = 齐次解 + 特解，记为

$$
q_j(t)=q_{1j}(t)+q_{2j}(t) \tag{2.2.4}
$$

原文对两者的分工说得很明白：$q_{1j}$ 由**初始条件**引起，是 (2.2.3) 对应齐次方程的通解；$q_{2j}$ 由**外力**引起。

初始条件那一部分是

$$
q_{1j}=\frac{1}{M_{\mathrm p j}}\left(\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol x_0\cos\omega_j t+\frac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\dot{\boldsymbol x}_0}{\omega_j}\sin\omega_j t\right) \tag{2.2.5}
$$

这里 $\boldsymbol x_0$、$\dot{\boldsymbol x}_0$ 是 $t=0$ 时刻的位移和速度向量（m、m/s）。这个式子的来历要用到正交性：把 $\boldsymbol x_0=\boldsymbol\Phi\boldsymbol q(0)$ 左乘 $\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M$，利用 $\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol\varphi_i=0\ (i\neq j)$，就得到“第 $j$ 个主坐标的初值”$q_j(0)=\dfrac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol x_0}{M_{\mathrm p j}}$，速度初值同理。所以分子 $\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol x_0$ 就是**初始状态在第 $j$ 阶模态上的投影**，除以模态质量才是主坐标本身。

外力那一部分用杜哈梅积分表达：

$$
q_{2j}(t)=\frac{1}{M_{\mathrm p j}\omega_j}\int_0^t\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f(\tau)\sin\omega_j(t-\tau)\,\mathrm d\tau \tag{2.2.6}
$$

读法：$\tau$ 是力作用的历史时刻，$\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f(\tau)\,\mathrm d\tau$ 是 $\mathrm d\tau$ 时间内的模态冲量，$\sin\omega_j(t-\tau)/\omega_j$ 是这个冲量到 $t$ 时刻还剩的影响（单自由度无阻尼单位脉冲响应），再除以模态质量、对全部历史积分并叠加。注意积分上限是 $t$，所以这是**只由 $t>0$ 之后的外力造成**的那部分响应，与初始条件无关。

### 特殊情况：$\omega_j=0$ 的刚体模态

原文特意点出：若某阶 $\omega_j=0$（系统存在刚体位移，例如无约束的悬浮系统），(2.2.6) 的分母为零不能直接用，须用**洛必达法则**取极限，结果为

$$
q_{2j}(t)=\frac{1}{M_{\mathrm p j}}\int_0^t(t-\tau)\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f(\tau)\,\mathrm d\tau \tag{2.2.7}
$$

物理上：$\omega_j=0$ 的模态没有回复力，外力造成的不是往复振动而是随时间不断累积的漂移，核函数从 $\sin\omega_j(t-\tau)/\omega_j$ 退化成线性增长的 $(t-\tau)$。这也是“无阻尼系统遇到常力会产生无界位移”的模态版本。

### 回到物理坐标：总响应

用坐标变换把主坐标变回物理坐标，就得到系统总位移响应

$$
\boldsymbol x(t)=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j}{M_{\mathrm p j}}\left(\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol x_0\cos\omega_j t+\frac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\dot{\boldsymbol x}_0}{\omega_j}\sin\omega_j t\right)+\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j}{M_{\mathrm p j}\omega_j}\int_0^t\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f(\tau)\sin\omega_j(t-\tau)\,\mathrm d\tau \tag{2.2.8}
$$

这是本片段第一个“完整答案”：**前半部分是初始条件引起的自由振动，后半部分是外力引起的受迫振动，两者按各阶振型线性叠加**。原文补充说“(2.2.8) 也适用于固有频率等于零或很大的情况”，意思是对 $\omega_j=0$ 应该换成 (2.2.7) 那种形式处理，而 $\omega_j$ 很大时该项贡献很小（见后面模态截断的讨论）。

### 简谐激励：稳态项与“伴随自由振动”

工程上最常见的是同频简谐激励 $\boldsymbol f=\boldsymbol F\sin\omega t$，其中 $\boldsymbol F^{\mathrm T}=[F_1\;F_2\;\cdots\;F_n]$ 是各坐标上外力幅值（N），各坐标激励频率都是 $\omega$。代入 (2.2.6) 得

$$
q_{2j}(t)=\frac{1}{M_{\mathrm p j}\omega_j}\int_0^t\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F\sin\omega\tau\sin\omega_j(t-\tau)\,\mathrm d\tau \tag{2.2.9}
$$

把 $\sin\omega\tau\sin\omega_j(t-\tau)$ 用积化和差展开再逐项积分，结果是

$$
q_{2j}=\frac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\sin\omega t-\frac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F\,\bar\omega_j}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\sin\omega_j t \tag{2.2.10}
$$

这里出现新符号：**第 $j$ 阶频率比** $\bar\omega_j=\omega/\omega_j$（无量纲），衡量激励频率离第 $j$ 阶固有频率有多近。分母 $1-\bar\omega_j^2$ 是这一整节的核心因子。

原文明确交代了 (2.2.10) 两项的身份：**第一项是稳态响应，第二项是简谐激励引起的伴随自由振动**（对应第 1 章式 (1.6.16)）。第二项值得强调——它虽然来自“自由振动”的形式，但起因是外力，频率是 $\omega_j$ 而不是 $\omega$，而且因为系统无阻尼，它**不会衰减**，永远与稳态项共存。所以对理想无阻尼系统谈“稳态响应”时，实际上是把这项人为分出去；真正稳定的只有第一项。

只取第一项，就得到简谐激励下的**稳态位移响应**

$$
\boldsymbol x=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F\sin\omega t \tag{2.2.11}
$$

和**稳态速度响应**

$$
\dot{\boldsymbol x}=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F\,\omega\sin\left(\omega t+\frac{\pi}{2}\right) \tag{2.2.12}
$$

两者相位差为 $\pi/2$（原文重复强调了两次）——这是无阻尼系统的特征：位移与速度正交，速度领先位移 $90^\circ$，能量在动能与势能之间来回倒，没有耗散。

**(2.2.11) 的适用前提必须写清**：系统无阻尼、$\boldsymbol M$、$\boldsymbol K$ 为实对称矩阵、激励为同频简谐、且 $\omega\neq\omega_j$（所有 $j$）。分母一旦为零，式子失效，需另作共振分析。

### 共振：振型自己“显影”

由 (2.2.11) 可以直接读出两个结论：

1. 稳态响应是 $n$ 个稳态主振动响应的叠加，**系统有 $n$ 个共振点，每一阶固有频率都是共振频率**；
2. 当 $\omega\to\omega_r$（即 $\bar\omega_r\to1$）时，第 $r$ 项分母趋于零，其振幅迅速增大，其他项与之相比可忽略，于是稳态响应近似为

$$
\boldsymbol x\approx\frac{\boldsymbol\varphi_r}{K_{\mathrm p r}(1-\bar\omega_r^{2})}\boldsymbol\varphi_r^{\mathrm T}\boldsymbol F\sin\omega_r t
$$

此时**系统位移的振幅分布规律与第 $r$ 阶固有振型 $\boldsymbol\varphi_r$ 一致**。物理图像：共振时整个系统按一个固定的形状（振型）整体振动，各坐标的振幅比例被锁定，与激励如何分布无关（只要 $\boldsymbol\varphi_r^{\mathrm T}\boldsymbol F\neq0$，即该阶确实被激起来）。原文顺势指出工程用途：可以借助共振实验测定多自由度系统的固有频率与固有振型。

关于**模态截断**，原文在本片段中只给了这一个特例（共振时单阶主导），**没有**给出一般意义上的截断判据。实际上“高频模态贡献小因而可以少取几阶”需要额外依据（比如激励频谱宽度、模态参与因子大小），本片段未涉及，这里只点一句而不展开。

**非简谐周期激励**的处理原文只用一句话带过：把它展成傅里叶级数，逐谐波求受迫振动响应，再利用线性常微分方程解的叠加性合成总响应。这一步成立的前提是**系统线性**。

### 三步流程与例 2.2.1 该怎么读

原文把振型叠加归纳为三个步骤，与自由振动情形类似：

1. 解广义本征值问题 (2.1.19)，得固有频率 $\omega_j$ 与固有振型 $\boldsymbol\varphi_j$；
2. 用振型正交性和初始条件定出 $q_{1j}$（式 (2.2.5)），用杜哈梅积分定出 $q_{2j}$（式 (2.2.6)）；
3. 用坐标变换回到物理坐标，得 $\boldsymbol x(t)$（式 (2.2.8)）。

例 2.2.1 演示的就是这条流水线，它的意义在于让你看到“模态参数一确定，剩下的只是代数运算”。该三自由度系统的固有频率、振型与模态参数直接引自例 2.1.1：

$$\omega_1=0.765\sqrt{k/m},\quad\omega_2=1.414\sqrt{k/m},\quad\omega_3=1.848\sqrt{k/m}$$

$$\boldsymbol\varphi_1^{\mathrm T}=[1\;\sqrt2\;1],\quad\boldsymbol\varphi_2^{\mathrm T}=[1\;0\;-1],\quad\boldsymbol\varphi_3^{\mathrm T}=[1\;-\sqrt2\;1]$$

$$M_{\mathrm p1}=4m,\quad M_{\mathrm p2}=2m,\quad M_{\mathrm p3}=4m$$

$$K_{\mathrm p1}=4(2-\sqrt2)k,\quad K_{\mathrm p2}=4k,\quad K_{\mathrm p3}=4(2+\sqrt2)k$$

第二步，只取 (2.2.10) 第一项，各主坐标稳态位移为

$$q_1=\frac{F_1+\sqrt2F_2+F_3}{K_{\mathrm p1}(1-\bar\omega_1^{2})}\sin\omega t,\quad q_2=\frac{F_1-F_3}{K_{\mathrm p2}(1-\bar\omega_2^{2})}\sin\omega t,\quad q_3=\frac{F_1-\sqrt2F_2+F_3}{K_{\mathrm p3}(1-\bar\omega_3^{2})}\sin\omega t$$

注意分子恰好是 $\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F$：第 2 阶的分子 $F_1-F_3$ 说明**作用在中间坐标上的力 $F_2$ 完全激不起第 2 阶模态**，因为 $\varphi_2$ 的中间分量为零。这就是模态力概念的实用价值。速度响应各项乘以 $\omega$ 且相位加 $\pi/2$，再次显示位移与速度差 $90^\circ$。

第三步，按 $\boldsymbol x=\boldsymbol\Phi\boldsymbol q$ 逐行相加：

$$x_1=q_1+q_2+q_3,\qquad x_2=\sqrt2\,(q_1-q_3),\qquad x_3=q_1-q_2+q_3$$

速度分量形式完全相同（把 $q$ 换成 $\dot q$）。可见物理坐标响应是各阶主振动的**加权和**，权重由模态力和该阶的共振放大因子共同决定。

## 2.2.2 机械阻抗：把微分方程换成矩阵代数

### 这一节要解决什么

上一节是纯解析路线，要求先知道 $\boldsymbol M$、$\boldsymbol K$、$\boldsymbol\Phi$。但在实验里，我们往往只能测“在某点施加一个简谐力、在另一点量响应”。机械阻抗方法就是为这种场景准备的：**它用一组随频率变化的复函数来综合描述系统的动态特性**，而且这些函数是“理论可算、实验可测”的，可以作为模型与实测之间的桥梁。原文明确列出了它的几项用途：检验系统数学模型的正确性并提高其精度、识别模态参数（如固有频率、固有振型）、以及从事振动监控或故障诊断。同时提醒，机械阻抗是频率的复函数，其性质可以用幅频特性、相频特性、实频特性、虚频特性、矢端图等方式表示。

### 从微分方程到矩阵代数：动刚度与动柔度

设简谐激振力为

$$
\boldsymbol f=\boldsymbol F\mathrm e^{\mathrm i\omega t} \tag{2.2.13}
$$

其中 $\boldsymbol F^{\mathrm T}=[F_1\;F_2\;\cdots\;F_n]$ 是简谐激振力的**复力幅向量**（各分量含幅值与初相）。因为系统线性、无阻尼，稳态振动必为**同频率**的简谐振动，于是可设

$$
\boldsymbol x=\boldsymbol X\mathrm e^{\mathrm i\omega t} \tag{2.2.14}
$$

$\boldsymbol X^{\mathrm T}=[X_1\;X_2\;\cdots\;X_n]$ 是位移响应的复振幅向量。把这两式代入 (2.2.1)，注意 $\ddot{\boldsymbol x}=-\omega^2\boldsymbol X\mathrm e^{\mathrm i\omega t}$，公共因子 $\mathrm e^{\mathrm i\omega t}$ 约掉，微分方程就变成了代数方程

$$
\boldsymbol Z\boldsymbol X=\boldsymbol F \tag{2.2.15}
$$

其中

$$
\boldsymbol Z=\boldsymbol K-\omega^2\boldsymbol M \tag{2.2.16}
$$

$\boldsymbol Z$ 称为系统的**位移阻抗矩阵**，也叫**动刚度矩阵**——名字很贴切：$\omega=0$ 时 $\boldsymbol Z=\boldsymbol K$ 退化为静刚度，$\omega$ 增大时 $-\omega^2\boldsymbol M$ 项（惯性效应）不断“抵消”刚度，这就是高频时响应急剧变小的根源。

它的逆矩阵

$$\boldsymbol H=\boldsymbol Z^{-1}$$

称为**位移导纳矩阵**或**动柔度矩阵**，也就是**位移频响矩阵**。于是

$$
\boldsymbol X=\boldsymbol H\boldsymbol F \tag{2.2.17}
$$

$$
\boldsymbol x=\boldsymbol H\boldsymbol F\mathrm e^{\mathrm i\omega t} \tag{2.2.18}
$$

### 元素叫什么、怎么理解

$\boldsymbol Z$ 与 $\boldsymbol H$ 的元素都有明确的物理含义：

| 位置 | $\boldsymbol Z$ 的元素 | $\boldsymbol H$ 的元素 |
| --- | --- | --- |
| 对角线 $r=r$ | 原点（直接）位移阻抗 | 原点（直接）位移导纳 |
| 非对角线 $r\neq s$ | 跨点（交叉）位移阻抗 | 跨点（交叉）位移导纳 |

也可以把它们理解为**动刚度影响系数**和**动柔度影响系数**；当 $\omega=0$ 时，它们分别退化为静刚度影响系数和静柔度影响系数。单自由度情形就是 $n=1$ 的特例：$z=k-m\omega^2$、$h=1/(k-m\omega^2)$，与第 1 章的机械阻抗完全对应。

### 为什么工程上更愿意用导纳

原文给了一个很好用的推理：按刚度影响系数的物理意义（固定其他坐标、只让一个坐标产生单位位移），阻抗矩阵元素“难以分析也难以测量”，因为它要求系统中**只能一点有响应**；而导纳矩阵元素只要求**在一点施加力**，其余点自由响应即可。所以导纳“容易分析也容易测量”。这正是实验模态分析测的总是频响函数 $\boldsymbol H$，而不是动刚度 $\boldsymbol Z$ 的原因。

### 导纳矩阵的模态展开：两种写法必然等价

现在来证明 2.2.1 节的 (2.2.11) 和阻抗路线的结果其实是同一个式子。利用坐标变换关系 $\boldsymbol K=\boldsymbol\Phi^{-\mathrm T}\boldsymbol K_{\mathrm p}\boldsymbol\Phi^{-1}$、$\boldsymbol M=\boldsymbol\Phi^{-\mathrm T}\boldsymbol M_{\mathrm p}\boldsymbol\Phi^{-1}$ 代入 (2.2.15)，得

$$
\boldsymbol\Phi^{-\mathrm T}(\boldsymbol K_{\mathrm p}-\omega^2\boldsymbol M_{\mathrm p})\boldsymbol\Phi^{-1}\boldsymbol X=\boldsymbol F \tag{2.2.20}
$$

因为 $\boldsymbol K_{\mathrm p}-\omega^2\boldsymbol M_{\mathrm p}$ 是对角矩阵，求逆只是对角元取倒数，左乘 $\boldsymbol\Phi^{\mathrm T}$ 即得

$$
\boldsymbol X=\boldsymbol\Phi(\boldsymbol K_{\mathrm p}-\omega^2\boldsymbol M_{\mathrm p})^{-1}\boldsymbol\Phi^{\mathrm T}\boldsymbol F \tag{2.2.21}
$$

与 (2.2.17) 比较，立刻得到 $\boldsymbol H$ 的两条等价表达式：

$$
\boldsymbol H=\boldsymbol\Phi(\boldsymbol K_{\mathrm p}-\omega^2\boldsymbol M_{\mathrm p})^{-1}\boldsymbol\Phi^{\mathrm T}=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}-\omega^2M_{\mathrm p j}}=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}(1-\bar\omega_j^{2})} \tag{2.2.22}
$$

其元素为

$$
H_{rs}=\sum_{j=1}^{n}\frac{\varphi_{rj}\varphi_{sj}}{K_{\mathrm p j}(1-\bar\omega_j^{2})} \tag{2.2.23}
$$

原文对 $H_{rs}$ 的物理含义说得很精确：**在第 $s$ 自由度上施加一个幅值为 1 的简谐激振力，在第 $r$ 自由度上产生的简谐响应**。这里 $\varphi_{rj}$ 是第 $j$ 阶振型的第 $r$ 个分量（无量纲），所以每一项的量纲是 1/(N/m) = m/N，与“位移/力”一致。

(2.2.22) 这个式子信息量很大，值得停一下：

- 每个模态对 $\boldsymbol H$ 的贡献是一个**秩 1 矩阵** $\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}$ 乘上一个标量共振因子。秩 1 意味着：单阶模态只能产生“沿 $\boldsymbol\varphi_j$ 方向”的响应，这从数学上解释了共振时位移分布必为振型形状。
- 分母 $K_{\mathrm p j}(1-\bar\omega_j^{2})$ 与 (2.2.11) 完全一样，所以共振点位置、共振时的放大倍数两种方法给的是同一套。
- 若 $\varphi_{rj}$ 或 $\varphi_{sj}$ 为零，第 $j$ 阶对 $H_{rs}$ 没有贡献——这与例 2.2.1 中“$F_2$ 激不起第 2 阶”是同一件事。做实验时，如果激振点恰好落在某阶振型的节点上，那一阶在实测频响曲线上会“消失”，不要误判为系统没有这一阶。

把 (2.2.22) 代回 (2.2.17)、(2.2.19)，得到 $\boldsymbol X=\sum_j\dfrac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\boldsymbol F$ 以及

$$
\boldsymbol x=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}(1-\bar\omega_j^{2})}\boldsymbol F\sin\omega t \tag{2.2.25}
$$

原文的结论是：(2.2.25) 与 (2.2.11) **完全相同**。也就是说，振型叠加与阻抗法只是“先解耦再叠加”和“先求逆再展开”两条不同的计算路径。

### 相位藏在哪里

无阻尼系统的稳态响应频率等于激振频率，并且**稳态位移与简谐激振力的相位只能同相或反相**（不是任意相位差）。原因很直接：$1-\bar\omega_j^2$ 是实数，可正可负，相位只剩下 $0$ 或 $\pi$。

原文给出了判读规则：

- **各物理坐标响应与激励之间**的相位关系，由 $\boldsymbol H\boldsymbol F$ 元素的**符号**决定：正号同相，负号反相；
- **各坐标响应彼此之间**的相位关系，由 $\boldsymbol X$ 元素的符号决定：同号彼此同相，异号彼此反相。

物理图像：激励频率低于某阶 $\omega_j$ 时该阶因子为正（响应跟随激励，准静态）；高于 $\omega_j$ 时该阶因子为负（响应滞后变成反相，惯性开始主导）。这正是单自由度“低频趋近静位移、高频反相且幅值趋零”在多自由度上的推广，只不过每一阶各有自己的“过零点”$\omega_j$，总响应是这些符号不同的项相加，所以跨过某阶固有频率时，某个坐标的相位会突变 $\pi$。

## 2.2.3 拉普拉斯变换：把初始条件也一并装进代数方程

### 为什么还要第三种方法

前两节都假定了“简谐激励、只看稳态”，而杜哈梅积分虽然能处理任意激励，却要在时域里做积分。拉普拉斯变换的出发点是：在复数域里做代数运算，再把结果反变换回时域，往往比直接在实数域求同样结果容易。原文本片段的任务就是验证这条路线也能得到 (2.2.33) 那样的通解，并且**顺带把初始条件处理掉**——这是它与卷积方法、傅里叶变换方法的关键区别。

变换对为

$$
F(s)=\int_0^\infty f(t)\mathrm e^{-st}\,\mathrm dt,\qquad f(t)=\frac{1}{2\pi\mathrm i}\int_{\alpha-\mathrm i\infty}^{\alpha+\mathrm i\infty}F(s)\mathrm e^{st}\,\mathrm ds \tag{2.2.26}
$$

其中 $s=\alpha+\mathrm i\omega\ (\alpha\geqslant0)$ 是复变量。原文特别指出：**若 $s=\mathrm i\omega$，拉普拉斯变换即退化为傅里叶变换**。这一点是后面把传递函数与频响函数接起来的钥匙。

### 变换后的方程：初始条件自动出现

对 (2.2.1) 逐项做拉普拉斯变换，位移的二阶导数用微分性质处理，得

$$
\left[\boldsymbol M s^2\boldsymbol X(s)-s\boldsymbol x(0)-\dot{\boldsymbol x}(0)\right]+\boldsymbol K\boldsymbol X(s)=\boldsymbol F(s) \tag{2.2.27}
$$

这里 $\boldsymbol X(s)$、$\boldsymbol F(s)$ 分别是 $\boldsymbol x(t)$、$\boldsymbol f(t)$ 的拉普拉斯变换。**注意与 (2.2.15) 的差别**：那里只有一个 $\boldsymbol Z\boldsymbol X=\boldsymbol F$，而这里多了 $-s\boldsymbol x(0)-\dot{\boldsymbol x}(0)$ 这一项——初始位移和初始速度被当成“等效激励”搬到了方程里，不需要另设齐次解。

若**初始条件为零**，则 (2.2.27) 化为

$$
(\boldsymbol M s^2+\boldsymbol K)\boldsymbol X(s)=\boldsymbol F(s) \tag{2.2.28}
$$

并定义

$$
\boldsymbol H(s)=(\boldsymbol M s^2+\boldsymbol K)^{-1} \tag{2.2.29}
$$

为**传递函数矩阵**，于是

$$
\boldsymbol X(s)=\boldsymbol H(s)\boldsymbol F(s) \tag{2.2.30}
$$

形式上和 (2.2.17) 一模一样，只是 $\boldsymbol H$ 的自变量从实频率 $\omega$ 换成了复变量 $s$。

### 传递函数的模态展开

用同样的 $\boldsymbol K=\boldsymbol\Phi^{-\mathrm T}\boldsymbol K_{\mathrm p}\boldsymbol\Phi^{-1}$、$\boldsymbol M=\boldsymbol\Phi^{-\mathrm T}\boldsymbol M_{\mathrm p}\boldsymbol\Phi^{-1}$ 代入 (2.2.29)，得

$$
\boldsymbol H(s)=\boldsymbol\Phi(\boldsymbol K_{\mathrm p}+s^2\boldsymbol M_{\mathrm p})^{-1}\boldsymbol\Phi^{\mathrm T}=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}+s^2M_{\mathrm p j}} \tag{2.2.31}
$$

**把 $s=\mathrm i\omega$ 代入 (2.2.31)**，因为 $s^2=-\omega^2$，分母变成 $K_{\mathrm p j}-\omega^2M_{\mathrm p j}$，立即回到 (2.2.22)——所以 $\boldsymbol H(\mathrm i\omega)$ 就是前面那个动柔度矩阵，也就是位移频响矩阵。原文明说这一点。于是

$$
\boldsymbol X(s)=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{K_{\mathrm p j}+s^2M_{\mathrm p j}}\boldsymbol F(s)=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j\boldsymbol\varphi_j^{\mathrm T}}{M_{\mathrm p j}(\omega_j^2+s^2)}\boldsymbol F(s) \tag{2.2.32}
$$

第二等式用了 $K_{\mathrm p j}=M_{\mathrm p j}\omega_j^2$。分母写成 $M_{\mathrm p j}(\omega_j^2+s^2)$ 的好处是：极点位置一眼看出在 $s=\pm\mathrm i\omega_j$，即虚轴上的纯虚数——这正是**无阻尼**系统的标志（有阻尼时极点会移入左半平面，响应衰减）。

### 反变换回到时域：得到了同一个杜哈梅积分

对 (2.2.32) 做拉普拉斯逆变换，用卷积定理（乘积的逆变换 = 各自逆变换的卷积），在零初始条件下得

$$
\boldsymbol x(t)=\sum_{j=1}^{n}\frac{\boldsymbol\varphi_j}{M_{\mathrm p j}\omega_j}\int_0^t\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f(\tau)\sin\omega_j(t-\tau)\,\mathrm d\tau \tag{2.2.33}
$$

原文强调这与 2.2.1 节的结果相同：这里没有直接用第 1 章的杜哈梅积分或卷积方法，而是通过拉普拉斯变换得到了同样的结果，并且“与第 1 章推导卷积方法的过程相比，拉普拉斯变换方法更加简单”。

同时原文也把边界讲清楚了：**上面用拉普拉斯变换给出的结果不包括初始扰动引起的自由振动**（因为已令初始条件为零），但**拉普拉斯变换方法本身是可以考虑初始条件的**（用 (2.2.27) 即可），这一点与卷积方法和傅里叶变换方法不同。

### 三个域，三种描述量

原文最后给出了一个很有概括力的对照：受迫振动分析可以在**时域**（杜哈梅积分）、**频域**（傅里叶变换）、**复数域**（拉普拉斯变换）进行，三个域里分别用三个量描述系统特性：

| 域 | 描述量 | 与另两者的关系 |
| --- | --- | --- |
| 时域 | 脉冲响应函数 $h(t)$ | 与频响函数构成傅里叶变换对 |
| 频域 | 频响函数 $\boldsymbol H(\mathrm i\omega)$ | 与传递函数在 $s=\mathrm i\omega$ 时相同 |
| 复数域 | 传递函数 $\boldsymbol H(s)$ | 与脉冲响应函数构成拉普拉斯变换对 |

因此借助变换方法，三种分析结果可以互相转化。注意这个对应关系成立的前提仍是**线性、定常（常系数）系统**：只有线性定常系统才有“传递函数”这个概念。

## 三种方法怎么分工：几条容易混淆的地方

把三节放在一起看，各自的任务分工其实很清楚。

**振型叠加法**是解析主力。它要求先解出全部固有频率与振型（需要 $\boldsymbol M$、$\boldsymbol K$ 已知且对称，振型对 $\boldsymbol M$、$\boldsymbol K$ 正交），代价是必须做完全部本征计算；好处是物理意义最清楚——每一项对应一阶模态，哪里共振、哪个力激不起哪一阶，一眼可见。它同时能给出瞬态（初始条件项 + 杜哈梅积分）与稳态（简谐激励下取 (2.2.11)），是唯一在本片段里直接给出通解的方法。

**机械阻抗法**本质上是振型叠加的“频率域整理版”，适合简谐激励、只关心稳态的场合，尤其是需要理论—实验对照的场合：测的是 $\boldsymbol H$ 的元素，物理上对应“一点加力、一点测响应”，一次激振、多点测量即可。它的局限也在这里：它天然只处理同频简谐稳态，不直接处理任意激励的瞬态；而且原阻抗 $\boldsymbol Z$ 的元素难以测量（要求一点有响应），实际用的都是导纳 $\boldsymbol H$。

**拉普拉斯变换法**的独特价值有两个。第一，初始条件被自动纳入方程 (2.2.27)，不需要像振型叠加那样手工拆出 $q_{1j}$。第二，它给出的是**传递函数矩阵**，这是控制系统、实验模态分析、以及任意激励卷积计算的通用语言。它的代价是要动用复变函数工具（逆变换、卷积定理），对零基础阶段而言理解成本高于杜哈梅积分，所以原文才说它“能得到同样结果”作为验证，而不是说它总是更方便。

最后是**阻抗与频响函数的关系**，这是最容易混淆之处：它们不是两个并列的物理量，而是**同一个矩阵的两种叫法**——$\boldsymbol Z(\omega)=\boldsymbol K-\omega^2\boldsymbol M$ 是动刚度，$\boldsymbol H=\boldsymbol Z^{-1}$ 是动柔度，二者互为逆；而频响函数就是 $\boldsymbol H$ 在 $s=\mathrm i\omega$ 时的取值。因此“原点阻抗”“原点导纳”“原点频响”说的是同一个对角元素，只是取倒数与否的区别。原文没有在本片段讨论有阻尼系统的阻抗（此时 $\boldsymbol Z=\boldsymbol K-\omega^2\boldsymbol M+\mathrm i\omega\boldsymbol C$，且若 $\boldsymbol C$ 非比例阻尼则 $\boldsymbol H$ 一般不能写成实振型的 $\sum_j$ 形式），这一点只作提示，不属本片段内容。

## 结论成立需要的前提：一张速查表

| 结论 | 需要的条件 |
| --- | --- |
| 式 (2.2.2) 能解耦、$P_j=\boldsymbol\varphi_j^{\mathrm T}\boldsymbol f$ | 系统**无阻尼**，$\boldsymbol M$、$\boldsymbol K$ 为实对称阵，振型对二者正交（实模态） |
| 式 (2.2.8) 通解（含初始条件项 + 杜哈梅积分） | 线性、无阻尼、单自由度化后各主坐标独立；$\omega_j=0$ 时须换用 (2.2.7) |
| 式 (2.2.11) 稳态响应、$n$ 个共振点 | 同频简谐激励、无阻尼、且 $\omega\neq\omega_j$（所有 $j$） |
| 共振时 $\boldsymbol x\propto\boldsymbol\varphi_r$ | 无阻尼、$\omega=\omega_r$，且 $\boldsymbol\varphi_r^{\mathrm T}\boldsymbol F\neq0$（该阶确被激起） |
| 式 (2.2.25) 与 (2.2.11) 相同 | 简谐稳态、无阻尼、$\boldsymbol Z$ 可逆 |
| $\boldsymbol H(\mathrm i\omega)$ 即频响、$s=\mathrm i\omega$ 时传递函数即频响 | 线性**定常**系统；无阻尼时极点在虚轴上，故“稳态”实为不衰减振动 |
| 拉普拉斯法 (2.2.33) 与杜哈梅积分一致 | 零初始条件；若初始条件非零须回到 (2.2.27) 求解 |

一句话收束：这一段真正教给你的能力，是**看到“无阻尼多自由度受迫振动”时，知道它既能被拆成 $n$ 个单自由度振动、也能被压缩成一个随频率变化的矩阵**，而这两件事之所以等价，靠的全是振型对 $\boldsymbol M$ 和 $\boldsymbol K$ 的正交性。

## §2.3 有阻尼之后，实模态还能不能用

前一节讨论的是**无阻尼**多自由度系统。无阻尼系统的振动方程只有质量项和刚度项，用固有振型矩阵 $\varPhi$ 做坐标变换，就能把 $n$ 个耦合方程拆成 $n$ 个互不相干的单自由度方程，这就是模态叠加法。

实际系统总有阻尼，方程变成

$$
M\ddot{x}+C\dot{x}+Kx=f \tag{2.3.1}
$$

其中 $M$ 是质量矩阵，$K$ 是刚度矩阵，$x$ 是各自由度位移组成的列向量，$f$ 是外激励列向量，$C$ 是**黏性阻尼矩阵**，其元素 $c_{rs}$ 的单位是 $\mathrm{N\cdot s/m}$（力与速度成正比，故称为“黏性”）。$C\dot{x}$ 这一项就是阻尼力。

问题在于：用同一个 $\varPhi$ 变换过去，$M$ 和 $K$ 都能变成对角矩阵，$C$ 却不一定。如果 $C$ 变换后还残留非对角元素，方程之间就仍有“阻性耦合”，模态叠加法这种解析方法就用不了，只能改用第 4 章的时间积分方法（数值逐步积分，对 $C$ 没有限制）。

所以本节要回答的是：**什么样的阻尼矩阵，能让实模态叠加法继续成立？** 答案就是“比例黏性阻尼”（也叫经典阻尼）。搞清楚这个条件后，前两节关于无阻尼系统的全部实模态结论，就可以原样搬过来用——这正是本节 2.3.2、2.3.3 两小节在做的事。

顺带交代一个背景：1877 年瑞利在《声学理论》中系统总结了保守弹性系统的振动理论。人们发现，无阻尼系统按某个固有频率振动（称为**主振动**、模态振动或固有振动）时，各自由度的相位差要么是 $0$（同相），要么是 $\pi$（反相），节点静止不动，整个系统呈现**驻波**性质，共振实验里能直接看到清晰的振型图像。正因为振型可以用**实**向量表示，才有了“实模态理论”这个名字。注意这句历史交代暗含一个判据：**能不能用实模态描述，等价于振型是不是驻波**。这一点在本节末尾还会用到。

## 2.3.1 从“阻尼”到“比例阻尼”：解耦的代价

### 阻尼在振动中扮演什么角色

原文先强调两件事，它们决定了后面所有推导的现实意义：

第一，**有阻尼的自由振动是暂态（瞬态）响应**，随时间不断衰减。无阻尼自由振动会永远等幅振荡下去，那是理想化；真实系统一旦离开平衡位置，振动终究会停下来。

第二，**阻尼能限制共振响应的峰值**。后面 2.3.3 会看到，共振峰高与模态阻尼比 $\xi_j$ 成反比，$\xi_j$ 越小峰越高；若 $\xi_j\to 0$，峰趋于无穷。所以阻尼不是小修正，它是决定共振危险程度的关键参数。

这里用的阻尼模型是**线性黏性阻尼**（或等效线性黏性阻尼），即阻尼力大小与速度大小成正比、方向与速度相反。它的好处是方程 (2.3.1) 对 $\dot{x}$ 是线性的，才能谈“线性系统”的整套理论。

原文也提醒：**阻尼的性质远比惯性和弹性复杂**。$M$ 由质量分布决定，$K$ 由弹性元件决定，这两者的性质人们已经清楚（对称、正定等）；而 $C$ 的性质了解得很不充分，通常只能靠工程经验和实验判断它是否对称。当系统存在局部阻尼或人工阻尼时，$C$ 往往**不是正定的**。这一点很要紧：$M$、$K$ 正定保证无阻尼系统稳定，而 $C$ 不正定并不意味着系统一定失稳，但意味着不能套用“$C$ 正定”的直觉。

### 解耦的数学条件：模态阻尼矩阵必须是对角阵

把坐标变换 $x=\varPhi q$（$q$ 是主坐标向量，即模态坐标）代入式 (2.3.1)，左乘 $\varPhi^{\mathrm{T}}$，并利用 $M$、$K$ 关于振型的正交性（$\varPhi^{\mathrm{T}}M\varPhi=M_{\mathrm{p}}$、$\varPhi^{\mathrm{T}}K\varPhi=K_{\mathrm{p}}$ 都是对角阵），方程里只剩下 $C$ 这一项可能不对角：

$$
C_{\mathrm{p}}=\varPhi^{\mathrm{T}}C\varPhi \tag{2.3.2}
$$

$C_{\mathrm{p}}$ 称为**模态阻尼矩阵**，其对角元素 $C_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}C\varphi_j$ 是第 $j$ 阶的模态阻尼系数（单位 $\mathrm{N\cdot s/m}$），$\varphi_j$ 是第 $j$ 阶实振型向量，$\varPhi$ 是由各 $\varphi_j$ 按列排成的**模态矩阵**。

**只要 $C_{\mathrm{p}}$ 是对角阵**，方程 (2.3.1) 就既没有弹性耦合、也没有惯性耦合，还没有阻性耦合——$n$ 个方程彻底独立。这样的阻尼被称为**比例黏性阻尼**，又称**经典阻尼**。“比例”二字说的是：$C$ 与 $M$、$K$ 在振型意义下“成比例”，因而被同一组振型同时对角化。

### 比例阻尼的三个等价判据

什么样的 $C$ 能做到这一点？原文给出三个条件，满足其一即可：

$$
KM^{-1}C=CM^{-1}K \tag{2.3.3a}
$$

$$
KC^{-1}M=MC^{-1}K \tag{2.3.3b}
$$

$$
CK^{-1}M=MK^{-1}C \tag{2.3.3c}
$$

这三个式子的形式很像是“$C$ 与 $M^{-1}K$ 可交换”的不同写法。理解它们的思路是：能被同一组实振型对角化的矩阵，彼此必须“可交换”（矩阵乘法的次序可以交换）。例如 $M^{-1}K$ 的特征向量就是振型 $\varphi_j$，若 $C$ 与它可交换，$C$ 也就以同一组 $\varphi_j$ 为特征向量，从而 $\varPhi^{\mathrm{T}}C\varPhi$ 对角。使用判据时要注意：式 (2.3.3b)、(2.3.3c) 含 $C^{-1}$，前提是 $C$ 可逆（即 $C$ 非奇异）；原文已指出 $C$ 可能不正定，所以这条要留意。

### 瑞利阻尼：工程上最常用的一种比例阻尼

直接验证 (2.3.3) 很麻烦，工程上更常用的是**瑞利阻尼**（Rayleigh damping）：

$$
C=aM+bK \tag{2.3.4}
$$

$a$ 的单位是 $\mathrm{s^{-1}}$，$b$ 的单位是 $\mathrm{s}$，两者都是**比例系数**，通常由实验确定。

为什么它一定满足比例阻尼？理由很简洁，而且是理解全节的关键推理，值得写清楚：

已知 $\varPhi^{\mathrm{T}}M\varPhi=M_{\mathrm{p}}=\mathrm{diag}(M_{\mathrm{p}j})$ 和 $\varPhi^{\mathrm{T}}K\varPhi=K_{\mathrm{p}}=\mathrm{diag}(K_{\mathrm{p}j})$ 都是对角阵。用 $\varPhi^{\mathrm{T}}$ 前乘、$\varPhi$ 后乘式 (2.3.4) 两端：

$$
C_{\mathrm{p}}=aM_{\mathrm{p}}+bK_{\mathrm{p}} \tag{2.3.5}
$$

**两个对角阵的线性组合仍然是对角阵**。所以 $C_{\mathrm{p}}=\mathrm{diag}(C_{\mathrm{p}j})$，$C_{\mathrm{p}j}=aM_{\mathrm{p}j}+bK_{\mathrm{p}j}$，解耦自动成立。也就是说，瑞利阻尼是用“$M$ 和 $K$ 的线性组合”来构造 $C$，从而把 $C$ 的未知性压缩成两个待定常数。

### 模态阻尼比：把阻尼折算到每一阶上

单自由度系统的标准形式是 $\ddot{x}+2\xi\omega_0\dot{x}+\omega_0^2x=0$，其中 $\xi$ 是**阻尼比**（无量纲）。多自由度系统解耦后，第 $j$ 个模态方程也可以化成这个形式。由此可以反读出该阶的模态阻尼比。

对模态坐标方程 $M_{\mathrm{p}j}\ddot{q}_j+C_{\mathrm{p}j}\dot{q}_j+K_{\mathrm{p}j}q_j=0$，两端除以 $M_{\mathrm{p}j}$：$\ddot{q}_j+\dfrac{C_{\mathrm{p}j}}{M_{\mathrm{p}j}}\dot{q}_j+\dfrac{K_{\mathrm{p}j}}{M_{\mathrm{p}j}}q_j=0$。与标准形式逐项对照，得 $\omega_j^2=K_{\mathrm{p}j}/M_{\mathrm{p}j}$、$2\xi_j\omega_j=C_{\mathrm{p}j}/M_{\mathrm{p}j}$，于是

$$
\xi_j=\frac{C_{\mathrm{p}j}}{2M_{\mathrm{p}j}\omega_j}=\frac{1}{2}\left(\frac{a}{\omega_j}+b\omega_j\right) \tag{2.3.6}
$$

第二个等号用了 $C_{\mathrm{p}j}=aM_{\mathrm{p}j}+bK_{\mathrm{p}j}=M_{\mathrm{p}j}(a+b\omega_j^2)$，再除以 $2M_{\mathrm{p}j}\omega_j$ 即得。这里 $\omega_j=\sqrt{K_{\mathrm{p}j}/M_{\mathrm{p}j}}$ 是**无阻尼**第 $j$ 阶固有角频率（$\mathrm{rad/s}$），$M_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}M\varphi_j$ 是**模态质量**，$K_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}K\varphi_j$ 是**模态刚度**。

式 (2.3.6) 有很直观的物理内容，建议记住它的形状：

- $a/\omega_j$ 这一项在**低频**（$\omega_j$ 小）时贡献大——质量比例阻尼主要压制低阶模态；
- $b\omega_j$ 这一项在**高频**时贡献大——刚度比例阻尼主要压制高阶模态。

所以 $\xi_j$ 随 $\omega_j$ 变化呈“U 形”，在 $\omega=\sqrt{a/b}$ 处取最小值。这也解释了为什么用一套 $(a,b)$ 无法让所有阶的阻尼比都等于实验值：两个参数只能定住两点。

### 反过来用：从实测阻尼比构造阻尼矩阵

工程上真正能测的是**模态阻尼比**（由自由振动衰减曲线或共振峰宽度得到），而不是 $C$ 的每个元素。式 (2.3.6) 正好提供了一个通道：测得 $\xi_j$ 就能回推 $a$、$b$。

把两阶的实测值 $\xi_1,\xi_2$ 与对应频率 $\omega_1,\omega_2$ 代入 (2.3.6) 并整理成 $2\xi_j\omega_j=a+b\omega_j^2$，两式相减消去 $a$：

$$
b=\frac{2(\xi_2\omega_2-\xi_1\omega_1)}{\omega_2^2-\omega_1^2},\qquad a=2\xi_1\omega_1-b\omega_1^2
$$

（这是式 (2.3.6) 的直接代数推论，前提是 $\omega_1\neq\omega_2$。）有了 $C=aM+bK$，就有了整个阻尼矩阵。原文强调：**瑞利阻尼对小物理阻尼情况具有较好的精度**，当 $\xi_j\le 0.2$ 时这种做法的实用性较好。$\xi_j>0.2$ 时精度就不再可靠——这是本节必须点明的适用边界之一。

如果不想绕道 $a$、$b$，也可以直接从模态阻尼构造 $C$。由式 (2.3.2) 反解并利用 $M=\varPhi^{-\mathrm{T}}M_{\mathrm{p}}\varPhi^{-1}$ 等关系，原文给出

$$
C=\varPhi^{-\mathrm{T}}C_{\mathrm{p}}\varPhi^{-1}=M\varPhi\left(M_{\mathrm{p}}^{-1}C_{\mathrm{p}}M_{\mathrm{p}}^{-1}\right)(M\varPhi)^{\mathrm{T}} \tag{2.3.7}
$$

其中 $M_{\mathrm{p}}^{-1}C_{\mathrm{p}}M_{\mathrm{p}}^{-1}=\mathrm{diag}\left(2\xi_j\omega_j/M_{\mathrm{p}j}\right)$ 仍是对角阵（因为 $C_{\mathrm{p}j}/M_{\mathrm{p}j}^2=2\xi_j\omega_j/M_{\mathrm{p}j}$）。把这个对角阵乘开，就得到 $C$ 按振型的求和形式

$$
C=\sum_{j=1}^{n}\frac{2\xi_j\omega_j}{M_{\mathrm{p}j}}\,M\varphi_j\varphi_j^{\mathrm{T}}M
$$

它说明：**比例阻尼矩阵由各阶振型、模态质量、模态阻尼比唯一确定**。这也是后面“振型阻尼”近似的出发点。

### 一个实用判据与一种近似

原文给出一句很有分量的话：只要实验观察到的固有振型是**驻波**，就可以用比例黏性阻尼模型来模拟系统真实阻尼。理由是驻波意味着相位差只有 0 和 $\pi$，振型能取实向量，与实模态理论的图像一致。这是一个**由现象反推模型**的判据，比检查 (2.3.3) 三个矩阵等式现实得多。

反过来，若 $C$ 不能被实固有振型完全对角化（即真实阻尼是非比例的），为了仍能使用实模态叠加，可以采取一种简化：**把 $C_{\mathrm{p}}$ 中的非对角元素强行令为零**，只保留对角元。这样处理的阻尼称为**振型阻尼**。原文明确指出，这种做法有时会引起不可忽略的误差。原因是：非对角元代表模态之间的阻尼耦合，强行丢掉等于忽略了模态间通过阻尼发生的能量传递；当耦合强、或模态密集时误差就大。所以“振型阻尼”是一个**近似**，不是严格结论，用它时必须清楚这一前提。

### 小结一句

到这里逻辑链已经闭合：$C_{\mathrm{p}}$ 对角 $\Leftrightarrow$ 无阻性耦合 $\Leftrightarrow$ 可用实模态叠加；瑞利阻尼 $C=aM+bK$ 通过“对角阵的线性组合仍对角”这一条，成为构造比例阻尼最方便的方式；模态阻尼比 $\xi_j$ 是把阻尼“分配到每一阶”的桥梁，$a$、$b$ 与 $\xi_j$ 可以互相换算；而这一切都建立在“小阻尼（$\xi_j\le0.2$）、振型近似驻波”的现实前提下。

## 2.3.2 时域特性分析：解耦之后逐阶求解

这一节的思路与 2.2.1节完全平行：无阻尼时怎么把耦合方程解耦成 $n$ 个单自由度方程、怎么用初始条件定常数，这里就怎么做——唯一的差别是每阶多了一个阻尼项。由此带来两个新的物理事实：自由振动一定随时间衰减；简谐激励下的稳态响应与激振力之间存在相位差（无阻尼时同相或反相，有阻尼时相位介于 $0$ 与 $\pi$ 之间）。

### 自由振动：$n$ 个互不相干的有阻尼单自由度系统

令式 (2.3.1) 中的 $f(t)=0$，用 $x=\varPhi q$ 变换并左乘 $\varPhi^{\mathrm{T}}$，利用 $M_{\mathrm{p}}$、$K_{\mathrm{p}}$、$C_{\mathrm{p}}$ 全为对角阵，得到

$$
M_{\mathrm{p}j}\ddot{q}_j+C_{\mathrm{p}j}\dot{q}_j+K_{\mathrm{p}j}q_j=0 \tag{2.3.8}
$$

两端除以 $M_{\mathrm{p}j}$，并代入 $K_{\mathrm{p}j}/M_{\mathrm{p}j}=\omega_j^2$、$C_{\mathrm{p}j}/M_{\mathrm{p}j}=2\xi_j\omega_j$：

$$
\ddot{q}_j+2\xi_j\omega_j\dot{q}_j+\omega_j^2q_j=0 \tag{2.3.9}
$$

这就是**模态坐标系下 $n$ 个独立的有阻尼单自由度自由振动方程**。$q_j$ 是第 $j$ 个主坐标（模态坐标），量纲是长度（与振型归一化方式有关，若 $\varphi_j$ 无量纲则 $q_j$ 是位移量纲）。注意这一步成立的全部依据就是“$C_{\mathrm{p}}$ 对角”——即比例阻尼前提，非比例阻尼下式 (2.3.8)(2.3.9) 写不出来。

式 (2.3.9) 与第 1 章单自由度有阻尼自由振动方程（原文式 1.3.11）形式相同，解也相同：

$$
q_j(t)=\mathrm{e}^{-\xi_j\omega_jt}\left(q_{j0}\cos\omega_{\mathrm{d}j}t+\frac{\dot{q}_{j0}+\xi_j\omega_jq_{j0}}{\omega_{\mathrm{d}j}}\sin\omega_{\mathrm{d}j}t\right) \tag{2.3.10}
$$

其中

$$
\omega_{\mathrm{d}j}=\omega_j\sqrt{1-\xi_j^2} \tag{2.3.11}
$$

是**有阻尼的第 $j$ 阶固有角频率**（阻尼固有频率，$\mathrm{rad/s}$），$\xi_j$ 是第 $j$ 阶模态阻尼比，$q_{j0}$、$\dot{q}_{j0}$ 是第 $j$ 个主坐标的初始位移与初始速度。式 (2.3.10) 的结构值得读一遍：$\mathrm{e}^{-\xi_j\omega_jt}$ 是衰减包络（衰减快慢由 $\xi_j\omega_j$ 决定，单位 $\mathrm{s^{-1}}$）；括号里是频率为 $\omega_{\mathrm{d}j}$ 的等幅振荡。$\xi_j<1$ 时才有 $0<\omega_{\mathrm{d}j}<\omega_j$，即**阻尼使振荡频率变低**；$\xi_j\ge1$ 时 $\omega_{\mathrm{d}j}$ 无意义（或为零），该阶不再振荡，式 (2.3.10) 也不再适用——这是它的隐含前提。

### 初始条件怎么从物理坐标换算到模态坐标

式 (2.3.10) 里的 $q_{j0}$、$\dot{q}_{j0}$ 不是直接给的，实际给的是物理坐标的初始位移 $x_0$ 和初始速度 $\dot{x}_0$。由坐标变换 $x=\varPhi q$ 得 $q=\varPhi^{-1}x$，再用振型关于质量的正交性（$M_{\mathrm{p}}$ 对角）把 $\varPhi^{-1}$ 写成 $\varPhi^{\mathrm{T}}M$ 的形式，得

$$
q_{j0}=\varphi_j^{\mathrm{T}}Mx_0/M_{\mathrm{p}j},\qquad \dot{q}_{j0}=\varphi_j^{\mathrm{T}}M\dot{x}_0/M_{\mathrm{p}j} \tag{2.3.12}
$$

**这一步的物理意义**：$\varphi_j^{\mathrm{T}}Mx_0$ 是把初始位移“投影”到第 $j$ 阶振型上（以 $M$ 为权重的内积），除以模态质量 $M_{\mathrm{p}j}$ 就是归一化后的幅值。所以初始条件对某一阶的“激发程度”，取决于初始位移/速度在**该阶振型方向上的投影**，不是看它总的大小。这一点在例题里会看得很清楚。

把 (2.3.12) 代入 (2.3.10)：

$$
q_j(t)=\frac{\mathrm{e}^{-\xi_j\omega_jt}}{M_{\mathrm{p}j}}\left(\varphi_j^{\mathrm{T}}Mx_0\cos\omega_{\mathrm{d}j}t+\frac{\varphi_j^{\mathrm{T}}M\dot{x}_0+\xi_j\omega_j\varphi_j^{\mathrm{T}}Mx_0}{\omega_{\mathrm{d}j}}\sin\omega_{\mathrm{d}j}t\right) \tag{2.3.13}
$$

再代回 $x=\varPhi q$ 并写成求和：

$$
x(t)=\sum_{j=1}^{n}\frac{\mathrm{e}^{-\xi_j\omega_jt}\varphi_j}{M_{\mathrm{p}j}}\left(\varphi_j^{\mathrm{T}}Mx_0\cos\omega_{\mathrm{d}j}t+\frac{\varphi_j^{\mathrm{T}}M\dot{x}_0+\xi_j\omega_j\varphi_j^{\mathrm{T}}Mx_0}{\omega_{\mathrm{d}j}}\sin\omega_{\mathrm{d}j}t\right) \tag{2.3.14}
$$

这就是**比例阻尼多自由度系统自由振动位移响应的模态叠加式**。适用前提：线性、定常、比例黏性阻尼、$0\le\xi_j<1$、振型已取实向量。若 $\xi_j\ge1$，该阶要按过阻尼/临界阻尼的单自由度解改写（原文未展开）。

### 例 2.3.1：两种解法为什么必须给出同一个答案

本节用一道两自由度例题来验证整条逻辑。系统由两个质量 $m$ 与三个阻尼 $c_1=c_2=c_3=c_0$、三个弹簧串接（图 2.3.1），初始条件 $x_0^{\mathrm{T}}=[0\ \ 0]$、$\dot{x}_0^{\mathrm{T}}=[v\ \ 0]$，即**只给第一个质量一个初速度**，第二个质量初始静止。

用达朗贝尔原理建立方程（对每个质量列力平衡，考虑惯性力、阻尼力、弹性力）：

$$
\begin{bmatrix}m&0\\0&m\end{bmatrix}\begin{bmatrix}\ddot{x}_1\\\ddot{x}_2\end{bmatrix}+\begin{bmatrix}2c&-c\\-c&2c\end{bmatrix}\begin{bmatrix}\dot{x}_1\\\dot{x}_2\end{bmatrix}+\begin{bmatrix}2k&-k\\-k&2k\end{bmatrix}\begin{bmatrix}x_1\\x_2\end{bmatrix}=\begin{bmatrix}0\\0\end{bmatrix} \tag{a}
$$

**先判断阻尼类型**：这里 $C=\dfrac{c}{k}K$，即 $a=0$、$b=c/k$ 的瑞利阻尼，当然满足 $KM^{-1}C=CM^{-1}K$，所以可以用实模态理论。这个判断必须在动手前做——它决定了下面能不能用模态叠加。

**(1) 求模态参数。** 广义本征方程 $(K-\omega^2M)\varphi=0$，频率方程 $\det(K-\omega^2M)=0$ 化简为 $(m\omega^2-k)(m\omega^2-3k)=0$，故

$$
\omega_1=\sqrt{\frac{k}{m}},\qquad \omega_2=\sqrt{\frac{3k}{m}}
$$

（$\omega_j$ 是无阻尼固有角频率，$\mathrm{rad/s}$。）代回本征方程并令第二分量取 $1$：

$$
\varphi_1=\begin{bmatrix}1\\1\end{bmatrix},\qquad \varphi_2=\begin{bmatrix}-1\\1\end{bmatrix} \tag{d}
$$

第一阶同相（两个质量一起动），第二阶反相（中间弹簧被压缩/拉伸）——都是**实向量**，可以用实模态。

由此算模态参数：$M_{\mathrm{p}1}=M_{\mathrm{p}2}=2m$，$K_{\mathrm{p}1}=2k$、$K_{\mathrm{p}2}=6k$（可用 $\omega_j^2=K_{\mathrm{p}j}/M_{\mathrm{p}j}$ 反查：$2k/2m=k/m$ （对），$6k/2m=3k/m$ （对）），$C_{\mathrm{p}1}=\varphi_1^{\mathrm{T}}C\varphi_1=2c$，$C_{\mathrm{p}2}=6c$。模态阻尼比按 (2.3.6)：

$$
\xi_1=\frac{C_{\mathrm{p}1}}{2\omega_1M_{\mathrm{p}1}}=\frac{c}{2\sqrt{mk}},\qquad \xi_2=\frac{C_{\mathrm{p}2}}{2\omega_2M_{\mathrm{p}2}}=\frac{3c}{2\sqrt{3mk}}
$$

（原文此处把 $\xi_2$ 印作 $3c/\sqrt{3mk}$，与式 (2.3.6) 代入的结果相差一个因子 2；读者以式 (2.3.6) 为准即可。注意 $\xi_2=\sqrt{3}\,\xi_1$：因为 $C\propto K$，即 $a=0$ 的纯刚度比例阻尼，高阶模态的阻尼比反而更大。）

**(2) 换算初始条件。** 代入 (2.3.12)：$q_{10}=q_{20}=0$（初位移为零，且 $\varphi^{\mathrm{T}}Mx_0=0$），$\dot{q}_{10}=\varphi_1^{\mathrm{T}}M\dot{x}_0/M_{\mathrm{p}1}=mv/(2m)=v/2$，$\dot{q}_{20}=\varphi_2^{\mathrm{T}}M\dot{x}_0/M_{\mathrm{p}2}=(-1)\cdot mv/(2m)=-v/2$。

**这里有一个很值得停下来看的结论**：初速度只加在第一个质量上，但两个模态的初始速度幅值都是 $v/2$，即**两阶被等幅激发**。原因是两个振型在第一个质量上的分量绝对值都是 $1$、模态质量又都是 $2m$，投影到两阶上的“份额”恰好相等。可见只看激励加在哪一个点、加多大，不能判断哪些模态被激起，而要看激励在该阶振型上的投影。

**(3) 求主坐标与物理坐标。** 因 $q_{j0}=0$，(2.3.10) 只剩正弦项：

$$
q_j(t)=\mathrm{e}^{-\xi_j\omega_jt}\,\frac{\dot{q}_{j0}}{\omega_{\mathrm{d}j}}\sin\omega_{\mathrm{d}j}t\qquad(j=1,2) \tag{e}
$$

代回 $x=\varphi_1q_1+\varphi_2q_2$，得

$$
x=\frac{v}{2}\left(\frac{\mathrm{e}^{-\xi_1\omega_1t}}{\omega_{\mathrm{d}1}}\sin\omega_{\mathrm{d}1}t\,\varphi_1-\frac{\mathrm{e}^{-\xi_2\omega_2t}}{\omega_{\mathrm{d}2}}\sin\omega_{\mathrm{d}2}t\,\varphi_3\right)
$$

其中 $\varphi_3=\varphi_2$。**这就是模态叠加法的结果**：两个衰减振荡的实振型按各自的包络线性组合。

**(4) 用直接解法对照。** 令解为 $x=\varphi\mathrm{e}^{\lambda t}$（这是有阻尼系统的标准试探解，$\lambda$ 一般是复数），代入 (a)，得到关于 $\varphi$ 的齐次代数方程：

$$
\begin{bmatrix}m\lambda^2+2c\lambda+2k&-c\lambda-k\\-c\lambda-k&m\lambda^2+2c\lambda+2k\end{bmatrix}\begin{bmatrix}\varphi_1\\\varphi_2\end{bmatrix}=\begin{bmatrix}0\\0\end{bmatrix} \tag{g}
$$

系数矩阵行列式为零（有非零解的条件），展开后**恰好因式分解**为

$$
(m\lambda^2+3c\lambda+3k)(m\lambda^2+c\lambda+k)=0 \tag{h}
$$

两个因子分别对应第二阶和第一阶。解得四个本征值，成两对共轭复根：

$$
\lambda_{1,2}=-\xi_1\omega_1\pm\mathrm{i}\omega_{\mathrm{d}1},\qquad \lambda_{3,4}=-\xi_2\omega_2\pm\mathrm{i}\omega_{\mathrm{d}2} \tag{k}
$$

（原文 (i) 先写成 $-\xi\omega\pm\mathrm{i}\omega\sqrt{1-\xi^2}$ 与 $-3\xi\omega\pm\mathrm{i}\omega\sqrt{3(1-3\xi^2)}$，其中 $\xi=c/(2m\omega)$、$\omega^2=k/m$；再用 (k) 把它换算成模态参数形式，两者一致。）

**关键的一步**：把本征值代回 (g) 求本征向量，得到

$$
\varphi_{1,2}=\begin{bmatrix}1\\1\end{bmatrix},\qquad \varphi_{3,4}=\begin{bmatrix}-1\\1\end{bmatrix} \tag{j}
$$

**式 (j) 与式 (d) 完全相同**。这是本节最重要的结论性观察：**比例黏性阻尼下，本征值虽然是复数，本征向量却退化为实向量，且与无阻尼系统的实振型一致**。原因是“对称系统 + 比例阻尼”这一组合——对称系统的本征值必成共轭对，本征向量也成共轭对，而比例阻尼让同一个实振型同时满足阻尼项和弹性项的对角化要求，共轭对取实部后就落到实向量上。于是 λ 的虚部给出阻尼固有频率 $\omega_{\mathrm{d}j}$，实部 $-\xi_j\omega_j$ 给出衰减率；模态信息全部保留在实振型里。

最后按常微分方程理论组合成通解，代入初始条件定出 $a_2=v/(2\omega_{\mathrm{d}1})$、$a_4=-v/(2\omega_{\mathrm{d}2})$，结果与模态叠加法完全一致。原文的结论是：**模态叠加方法和直接解法的结果是相同的**。这不只是算例的巧合，而是“$C_{\mathrm{p}}$ 对角”这一条件的必然结果。

### 受迫振动：模态力与杜哈梅积分

令 $f(t)\neq0$，同样的变换给出

$$
M_{\mathrm{p}j}\ddot{q}_j+C_{\mathrm{p}j}\dot{q}_j+K_{\mathrm{p}j}q_j=P_j \tag{2.3.15}
$$

其中

$$
P_j=\varphi_j^{\mathrm{T}}f
$$

是**第 $j$ 阶模态力**（量纲为力，$\mathrm{N}$），物理意义是外激励在第 $j$ 阶振型方向上的投影。注意模态力是随时间变化的，$\varphi_j^{\mathrm{T}}f$ 只是把空间上的分布折算到该阶上。两端除以 $M_{\mathrm{p}j}$：

$$
\ddot{q}_j+2\xi_j\omega_j\dot{q}_j+\omega_j^2q_j=\frac{P_j}{M_{\mathrm{p}j}} \tag{2.3.16}
$$

其齐次通解 $q_{1j}$ 已在 (2.3.13) 中给出（由初始条件引起的自由振动）；特解 $q_{2j}$ 由**杜哈梅积分**（把激励看成一系列脉冲的叠加，再对脉冲响应积分）给出：

$$
q_{2j}(t)=\int_0^tP_j(\tau)h_j(t-\tau)\,\mathrm{d}\tau \tag{2.3.17}
$$

其中

$$
h_j(t-\tau)=\frac{\mathrm{e}^{-\xi_j\omega_j(t-\tau)}}{M_{\mathrm{p}j}\omega_{\mathrm{d}j}}\sin\omega_{\mathrm{d}j}(t-\tau) \tag{2.3.18}
$$

是**主坐标脉冲响应函数**，即 $t=\tau$ 时刻在第 $j$ 个模态上加一个单位冲量后，该模态坐标的自由衰减振动。三个因子各有含义：$\dfrac{1}{M_{\mathrm{p}j}\omega_{\mathrm{d}j}}$ 是初速度型响应幅值（冲量给的是速度突跳，除以 $\omega_{\mathrm{d}}$ 变位移），$\mathrm{e}^{-\xi_j\omega_j(t-\tau)}$ 是衰减，$\sin\omega_{\mathrm{d}j}(t-\tau)$ 是振荡。**它只适用于线性、比例阻尼、$0\le\xi_j<1$ 的系统**。

代回 $x=\varPhi q$，得一般激励下（零初始条件）的位移响应：

$$
x(t)=\sum_{j=1}^{n}\frac{\varphi_j}{M_{\mathrm{p}j}\omega_{\mathrm{d}j}}\int_0^t\varphi_j^{\mathrm{T}}f(\tau)\,\mathrm{e}^{-\xi_j\omega_j(t-\tau)}\sin\omega_{\mathrm{d}j}(t-\tau)\,\mathrm{d}\tau \tag{2.3.19}
$$

注意 $\varphi_j^{\mathrm{T}}f(\tau)$ 已换回模态力的写法。**如果初始条件非零**，还要把 (2.3.13) 的自由振动项加上去——这就是**线性系统的叠加**：零输入响应 + 零状态响应。原文建议读者用拉普拉斯变换自行推出 (2.3.19)，思路是 $q_j$ 的传递函数为 $1/(M_{\mathrm{p}j}s^2+C_{\mathrm{p}j}s+K_{\mathrm{p}j})$，与激励的拉氏变换相乘再反演。

### 简谐激励：稳态响应与伴随自由振动

取 $f(t)=F\sin\omega t$，$F^{\mathrm{T}}=[F_1\ F_2\ \cdots\ F_n]$ 是**激振力幅值向量**（$\mathrm{N}$），$\omega$ 是激励角频率（$\mathrm{rad/s}$）。代入 (2.3.17) 做完积分，原文给出

$$
q_{2j}(t)=\frac{\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}\beta_j\sin(\omega t-\theta_j)+\frac{\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}\beta_j\,\mathrm{e}^{-\xi_j\omega_jt}\left[\sin\theta_j\cos\omega_{\mathrm{d}j}t+\frac{1}{\omega_{\mathrm{d}j}}(\xi_j\omega_j\sin\theta_j-\omega\cos\theta_j)\sin\omega_{\mathrm{d}j}t\right] \tag{2.3.20}
$$

其中 $\theta_j$ 是第 $j$ 阶主坐标**稳态位移响应与激振力之间的相位差**，$\beta_j$ 是第 $j$ 阶主坐标位移响应的**振幅放大因数**（无量纲，即动力放大系数）：

$$
\theta_j=\arccos\frac{1-\bar\omega_j^2}{\sqrt{(1-\bar\omega_j^2)^2+(2\xi_j\bar\omega_j)^2}},\qquad
\beta_j=\frac{1}{\sqrt{(1-\bar\omega_j^2)^2+(2\xi_j\bar\omega_j)^2}} \tag{2.3.21}
$$

这里 $\bar\omega_j=\omega/\omega_j$ 是**频率比**（激励频率与该阶无阻尼固有频率之比，无量纲）。$\beta_j$ 的分母就是单自由度系统动力放大系数的标准形式，说明解耦之后每一阶就是一个标准的有阻尼单自由度问题。

**式 (2.3.20) 的两项必须分清**（这一点极易混淆）：

- **第一项是稳态响应**：频率恒为 $\omega$（与激励同频），幅值不随时间衰减，相位滞后 $\theta_j$。它来自激励的持续作用。
- **第二项是伴随自由振动**：频率是该阶的 $\omega_{\mathrm{d}j}$，包络 $\mathrm{e}^{-\xi_j\omega_jt}$ 随时间衰减。它是激励“启动”时激起的瞬态，由初始静止条件与激励的衔接产生。

所以完整的解包含两个不同频率的成分，只有 $t$ 足够大、瞬态衰减殆尽后，才只剩下第一项。**“稳态响应”这个词只在简谐（或周期）激励、且 $t\to\infty$ 的意义下成立**——对任意非周期激励 $f(t)$，就不存在“稳态”，只有 (2.3.19) 那样的全时程响应。

代回坐标变换，物理坐标的稳态位移响应为

$$
x=\sum_{j=1}^{n}\varphi_j\frac{\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}\beta_j\sin(\omega t-\theta_j) \tag{2.3.22}
$$

这个式子的读法值得强调：**每一项都是“振型 × 该阶的标量放大倍数 × 相位滞后的正弦”**。$\dfrac{\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}$ 是第 $j$ 阶的拟静位移（把模态力当静力加载时的位移），$\beta_j$ 是动力放大，$\theta_j$ 是相位滞后。若某一阶 $\omega_j$ 接近 $\omega$，则 $\bar\omega_j\to1$、$\beta_j\to1/(2\xi_j)$，该阶项在求和中占绝对主导——这就是**共振时响应由单一模态控制的物理图像**，也是模态截断在共振附近通常很准的原因。

## 2.3.3 频域特性分析：动柔度矩阵的模态展开

这一节的方法与 2.2.2 平行：不去求时间历程，而是考察**简谐激励与稳态响应之间的复幅值关系**。之所以叫“频域”，是因为这样得到的关系只依赖激励频率 $\omega$，把时间这个变量消掉了。

### 动刚度、动柔度与频响函数

设 $f=F\mathrm{e}^{\mathrm{i}\omega t}$，稳态响应 $x=X\mathrm{e}^{\mathrm{i}\omega t}$，其中 $F$、$X$ 都是**复幅值向量**（复数的模为幅值，辐角为相位）。代入 (2.3.1)：$\mathrm{e}^{\mathrm{i}\omega t}$ 可以约掉（求导只是乘 $\mathrm{i}\omega$、乘 $-\omega^2$），得

$$
(K-\omega^2M+\mathrm{i}\omega C)X=F \tag{2.3.23}
$$

括号里的矩阵称为**动刚度矩阵**：

$$
Z(\omega)=K-\omega^2M+\mathrm{i}\omega C \tag{2.3.24}
$$

它的三项分别对应弹性、惯性、阻尼：$K$ 是静刚度（单位 $\mathrm{N/m}$），$-\omega^2M$ 是惯性“负刚度”，$\mathrm{i}\omega C$ 是阻尼项（$\mathrm{i}$ 表示它比位移超前 $\pi/2$ 相位，即与速度同相）。

式 (2.3.23) 可写成

$$
X=H(\omega)F \tag{2.3.25}
$$

其中

$$
H(\omega)=[K-\omega^2M+\mathrm{i}\omega C]^{-1} \tag{2.3.26}
$$

是 $Z$ 的逆矩阵，称为**动柔度矩阵**或**位移频响函数矩阵**（元素单位 $\mathrm{m/N}$）。式 (2.3.25) 建立了激振力幅值向量与稳态位移幅值向量之间的代数关系——原本的微分方程组变成了一个复数线性方程组。稳态响应写成

$$
x=HF\,\mathrm{e}^{\mathrm{i}\omega t} \tag{2.3.27}
$$

要注意 $H(\omega)$ 的存在前提是 $Z$ 可逆，即 $\det Z\neq0$；在无阻尼且 $\omega=\omega_j$ 时 $\det Z=0$，$H$ 无定义（幅值趋于无穷），这正是“无阻尼共振”的数学表现。有阻尼（各阶 $\xi_j>0$）时，对实频率 $\omega$，$Z$ 一般可逆，所以 $H$ 有界，共振峰有限——这就是阻尼“限制共振峰值”的定量含义。

### 频响函数的模态展开

下面的推导是本节最核心的一步。把 $M$、$K$、$C$ 都用振型矩阵表出：$K=\varPhi^{-\mathrm{T}}K_{\mathrm{p}}\varPhi^{-1}$、$M=\varPhi^{-\mathrm{T}}M_{\mathrm{p}}\varPhi^{-1}$、$C=\varPhi^{-\mathrm{T}}C_{\mathrm{p}}\varPhi^{-1}$，代入 (2.3.26) 并提取公因子：

$$
H(\omega)=\varPhi\left(K_{\mathrm{p}}-\omega^2M_{\mathrm{p}}+\mathrm{i}\omega C_{\mathrm{p}}\right)^{-1}\varPhi^{\mathrm{T}} \tag{2.3.28}
$$

**这一步能成立，全靠 $K_{\mathrm{p}}$、$M_{\mathrm{p}}$、$C_{\mathrm{p}}$ 同时是对角阵**：只有对角阵的逆才等于“对角元取倒数”，才能把矩阵求逆变成 $n$ 个标量求倒数。于是括号内取逆后仍是 $n$ 个独立标量，乘开 $\varPhi(\cdot)\varPhi^{\mathrm{T}}$ 就是外积求和：

$$
H(\omega)=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}}{K_{\mathrm{p}j}-\omega^2M_{\mathrm{p}j}+\mathrm{i}\omega C_{\mathrm{p}j}}=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}}{K_{\mathrm{p}j}\left(1-\bar\omega_j^2+2\mathrm{i}\bar\omega_j\xi_j\right)}=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}}{K_{\mathrm{p}j}}\beta_j\mathrm{e}^{-\mathrm{i}\theta_j} \tag{2.3.29}
$$

第三个等号用了 $1-\bar\omega_j^2+2\mathrm{i}\bar\omega_j\xi_j=\dfrac{1}{\beta_j}\mathrm{e}^{\mathrm{i}\theta_j}$，$\beta_j$、$\theta_j$ 的表达式见 (2.3.21)。

式 (2.3.29) 是**比例阻尼系统的频响函数模态展开**，也是实验模态分析的理论基础。逐项看：

- $\varphi_j\varphi_j^{\mathrm{T}}$ 是一个 $n\times n$ 的**秩 1 矩阵**（列向量乘行向量），它只包含第 $j$ 阶振型的**空间信息**；
- $\dfrac{1}{K_{\mathrm{p}j}}\beta_j\mathrm{e}^{-\mathrm{i}\theta_j}$ 是**标量**，只包含第 $j$ 阶的**频率信息**（共振位置、峰值、相位）；
- 二者相乘再求和，说明**空间形状与频率特性是分离的**——这正是实模态理论（比例阻尼）最本质的结论。非比例阻尼下这种“分离”不成立，频响函数的分子不再能写成单个实振型的外积，这也是复模态理论必须出现的原因。

写成元素形式：

$$
H_{rs}=\sum_{j=1}^{n}\frac{\varphi_{rj}\varphi_{sj}}{K_{\mathrm{p}j}\left(1-\bar\omega_j^2+2\mathrm{i}\bar\omega_j\xi_j\right)} \tag{2.3.30}
$$

$H_{rs}$ 的物理意义是：**只在 $s$ 点施加单位简谐力、在 $r$ 点测位移**所得的复幅值。分子 $\varphi_{rj}\varphi_{sj}$ 说明“激励点和测点在该阶振型上的分量越大，该阶贡献越大”；若某阶在 $s$ 点或 $r$ 点恰有节点（$\varphi_{sj}=0$ 或 $\varphi_{rj}=0$），该阶在 $H_{rs}$ 中就完全消失——这就是实验中“激不起来”或“测不到”某一阶的原因。由于 $M$、$K$、$C$ 对称，$H_{rs}=H_{sr}$（**互易性**），换激励点与测点位置结果相同。注意这个互易性以三个矩阵都**对称**为前提，$C$ 非对称时不成立。

位移稳态响应的复幅值与时间历程分别为

$$
X=HF=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}\beta_j\mathrm{e}^{-\mathrm{i}\theta_j} \tag{2.3.31}
$$

$$
x=X\mathrm{e}^{\mathrm{i}\omega t}=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}F}{K_{\mathrm{p}j}}\beta_j\mathrm{e}^{\mathrm{i}(\omega t-\theta_j)} \tag{2.3.32}
$$

如果实际外力是 $f(t)=F\sin\omega t$，则位移稳态响应就是 (2.3.32) 的**虚部**，取虚部后与 (2.3.22) 完全相同。这条对照很重要：**频域的复指数结果是时域实正弦结果的“封装”**，两者不是两套理论，而是同一结果的两种写法。

### 三个极限：从频响函数读出物理图像

式 (2.3.29) 的价值在于，取极限就能读出整个系统的行为。以下结论均由 (2.3.21)、(2.3.29) 取极限直接得出。

**低频 $\omega\ll\omega_1$（准静态）**：各阶 $\bar\omega_j\to0$，$\beta_j\to1$、$\theta_j\to0$，于是

$$
H(0)=\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}}{K_{\mathrm{p}j}}=K^{-1}
$$

即**响应趋近静位移**，惯性项和阻尼项都可以忽略。这也是“为什么可以用静态刚度校核低频响应”的依据。

**共振 $\omega=\omega_j$（某阶主导）**：该阶 $\bar\omega_j=1$、$\beta_j=1/(2\xi_j)$、$\theta_j=\pi/2$，其余阶贡献有限，求和中只剩这一项：

$$
H(\omega_j)\approx\frac{\varphi_j\varphi_j^{\mathrm{T}}}{2\mathrm{i}\xi_jK_{\mathrm{p}j}}
$$

峰值与 $\xi_j$ 成反比，相位滞后 $\pi/2$。**这张图像说明：共振峰的高度由该阶阻尼比单独控制，别的阶帮不上忙。**

**高频 $\omega\gg\omega_n$（惯性主导）**：$\bar\omega_j\to\infty$，$\beta_j\to1/\bar\omega_j^2$，$\theta_j\to\pi$，各项近似为 $\dfrac{\varphi_j\varphi_j^{\mathrm{T}}}{-\omega^2M_{\mathrm{p}j}}$，求和得

$$
H(\omega)\approx-\frac{1}{\omega^2}\sum_{j=1}^{n}\frac{\varphi_j\varphi_j^{\mathrm{T}}}{M_{\mathrm{p}j}}=-\frac{M^{-1}}{\omega^2}
$$

即高频时刚度与阻尼都不重要，**惯性起主导作用**，响应幅值按 $1/\omega^2$ 衰减，相位趋于反相（$-\pi$）。这一条对隔振设计很关键：高频段要靠“质量”挡振，而不是靠刚度。

## 几组必须分清的概念

**比例黏性阻尼 vs 非比例黏性阻尼。** 判据是 $C_{\mathrm{p}}=\varPhi^{\mathrm{T}}C\varPhi$ 是否为对角阵（等价于 (2.3.3) 三式之一）；瑞利阻尼 $C=aM+bK$ 只是其中最常见的一类充分条件，不是全部比例阻尼。比例阻尼下方程可按实振型完全解耦，实模态叠加法直接可用；非比例阻尼下 $C_{\mathrm{p}}$ 有非对角元，模态之间通过阻尼交换能量，实模态无法完全解耦，必须用复模态理论或直接时间积分。原文提到的折中做法是把 $C_{\mathrm{p}}$ 的非对角元置零得到“**振型阻尼**”，这只是近似，误差有时不可忽略。

**实模态 vs 复模态。** 二者的分水岭不是本征值，而是**本征向量**。欠阻尼时本征值为共轭复数，但比例阻尼下本征向量可以取实向量，且与无阻尼振型相同（例 2.3.1 中式 (j) 与式 (d) 相同就是证据）——这就是“复模态退化为实模态”。一旦阻尼是非比例的，本征向量也变成复向量（各自由度相位差不再是 $0$ 或 $\pi$），振型不再驻波，实模态理论失效。

**模态阻尼比 $\xi_j$ vs 物理阻尼系数 $c$。** $c$ 是元件的物理参数（$\mathrm{N\cdot s/m}$），$C$ 的矩阵元素；$\xi_j$ 是把阻尼折算到第 $j$ 阶后的**无量纲**结果，随阶次变化。同一次实验测的是 $\xi_j$，瑞利阻尼的 $a$、$b$ 是让 $\xi_j$ 与实测吻合的拟合参数。

**稳态响应 vs 瞬态响应。** 有阻尼自由振动一定是暂态，按 $\mathrm{e}^{-\xi_j\omega_jt}$ 衰减；简谐激励下解含稳态项（同频、不衰减）与伴随自由振动项（$\omega_{\mathrm{d}j}$、衰减）两部分。只取稳态项，前提是简谐激励且 $t$ 足够大。任意激励情形只有 (2.3.19) 的全时程解加初始条件项。

**模态叠加 vs 模态截断。** 式 (2.3.14)、(2.3.19)、(2.3.29) 的求和都是 $j=1$ 到 $n$，是**精确的**（在比例阻尼前提下）。工程上只取前若干阶，是近似，其合理性依赖“高阶贡献小”或“激励不含高频分量”；在共振附近通常只需一两阶即可，但在宽频激励、或关心局部高频响应时截断会明显失真。原文未展开截断准则，这里只点明它是一条**近似**，不是定理。

## 这段的所有结论依赖哪些前提

把适用边界集中列一下，方便复习时逐条对照（每条都对应上文的具体式子）：

| 前提 | 影响哪些结论 | 违反后果 |
|---|---|---|
| 线性、定常系统 | 全部式子 | 叠加原理不成立，模态方法失效 |
| 黏性阻尼（力与速度成正比） | (2.3.1) 及以后 | 需换用其他阻尼模型 |
| $C_{\mathrm{p}}$ 为对角阵（比例阻尼） | (2.3.8)(2.3.9)(2.3.14)(2.3.19)(2.3.29) | 实模态无法解耦，须用复模态或时间积分 |
| 瑞利形式 $C=aM+bK$ | (2.3.5)(2.3.6) 及 $a,b$ 反算 | 只是比例阻尼的一个充分条件，非必要条件 |
| $\xi_j\le0.2$ | 用实测 $\xi_j$ 拟合 $a,b$ 的实用性 | 精度下降（原文明确指出） |
| $0\le\xi_j<1$（欠阻尼） | (2.3.10)(2.3.11)(2.3.18) | $\omega_{\mathrm{d}j}$ 无意义，须改用过阻尼解 |
| $M$、$K$、$C$ 对称 | 实振型、$H_{rs}=H_{sr}$ 互易性 | 非对称系统本征向量可为复向量 |
| 简谐激励 + $t$ 足够大 | (2.3.22)(2.3.27)(2.3.32)（稳态） | 只有全时程响应 (2.3.19) |
| 求和取满 $n$ 阶 | 模态叠加的“精确性” | 截断即近似 |

最后回到本节开头那个问题：**有阻尼之后实模态还能不能用？** 答案是有条件的“能”——条件是 $C$ 能被实振型对角化，即比例阻尼。一旦这个条件成立，无阻尼情形的整套实模态工具（正交性、模态叠加、脉冲响应、频响函数）可以逐条搬过来，只需把 $\omega_j$ 换成 $\omega_{\mathrm{d}j}$、把每阶配上自己的 $\xi_j$。一旦不成立，本征向量就变成复的，本节所有公式的推导基础（对角化）消失，必须转入复模态理论——这正是原文随后处理非比例阻尼的出发点。

## §2.4.1 为什么非比例阻尼不能再套实模态

对无阻尼和比例黏性阻尼的多自由度系统，我们在实模态理论里做过一件事：用固有振型矩阵把耦合的 $n$ 个二阶方程变成 $n$ 个互不耦合的单自由度方程，然后逐阶求解再叠加。这套办法之所以行得通，前提是阻尼矩阵 $C$ 能被无阻尼振型对角化（比例阻尼的定义就是如此）。

本节要处理的是这个前提失效的情形。先把记号交代清楚：$M$ 是质量矩阵（实对称正定，元素单位 kg），$K$ 是刚度矩阵（实对称半正定，单位 N/m），$C$ 是黏性阻尼矩阵（实对称，元素 $c$ 的单位 N·s/m），$x$ 是 $n$ 维位移向量，$\dot x$ 是速度，$\ddot x$ 是加速度，$f$ 是外激励力向量。系统的运动微分方程为

$$
M\ddot{x}+C\dot{x}+Kx=f \tag{2.4.1}
$$

原文首先说明了一件事：只要 $M$、$K$、$C$ 都是实对称的（这叫**对称系统**），本征值可以是实数也可以是复数；若为复数，一定成共轭对出现。又因为正定阻尼持续耗能，振幅只会衰减，所以本征值不可能是正实数。阻尼很小（$c>0$ 且很小）时本征值是实部为负的共轭复数；阻尼增大到某个临界值，一对共轭复根变成一个负实重根，再增大就分成两个相异的负实根。这段描述对应单自由度里"欠阻尼—临界阻尼—过阻尼"的三段式，只不过现在是对整个多自由度系统整体说的。

真正的困难在于模态的形状。实模态理论里，主振动中节点（振型为零的点）位置固定不动，整个系统以同一相位来回摆，形成**驻波**。但对非比例黏性阻尼系统，即使只看同一阶主振动，节点位置也随时间移动，振动变成**行波**。这就是实模态理论无法描述的现象——它给出的一组实振型根本装不下这种"各点不同时到达"的运动。

于是原文换了一条路：不再死守 $n$ 维的物理坐标，而是把问题抬到 $2n$ 维的**状态空间**里去做。这套理论叫复模态理论。要点是：它对比例阻尼同样适用（退化为实模态的结论），但对非比例阻尼才是必需的。

顺带说明，原文明确只讲复模态叠加方法，不涉及机械阻抗法和拉普拉斯变换法；而且本节只讨论对称系统。

## 把 $n$ 个二阶方程换成一阶：状态空间方程组的建立

这一节解决的是技术上的第一步：怎样把二阶方程组降阶，同时保证矩阵的对称性不丢失——对称性正是后面正交性能成立的根本。

做法是引入一个恒等于零的式子

$$
M\dot{x}-M\dot{x}=0
$$

它看上去毫无意义，作用却是把方程"凑"成对称形式。定义状态变量

$$
q=\begin{bmatrix}\dot{x}\\ x\end{bmatrix} \tag{2.4.2}
$$

$q$ 是 $2n$ 维列向量，前 $n$ 个分量是速度、后 $n$ 个是位移。这里要提醒一个容易被忽略的点：$q$ 的上下两块**量纲不同**，上块是 m/s，下块是 m。以后所有与 $q$ 有关的运算都要记住这一点。

把式(2.4.1)和这个恒等式拼起来，可以写成

$$
\widetilde{M}\dot{q}+\widetilde{K}q=\widetilde{f} \tag{2.4.3}
$$

其中

$$
\widetilde{M}=\begin{bmatrix}0 & M\\ M & C\end{bmatrix},\qquad
\widetilde{K}=\begin{bmatrix}-M & 0\\ 0 & K\end{bmatrix},\qquad
\widetilde{f}=\begin{bmatrix}0\\ f\end{bmatrix} \tag{2.4.4}
$$

可以逐块验算一下这个改写为什么对：把式(2.4.3)按上下两块写开，上块是 $M\dot{x}-M\dot{x}=0$（恒等式），下块是 $M\ddot{x}+C\dot{x}+Kx=f$，正好就是原方程。所以这一步没有引入任何新物理，只是重排。

关键性质：因为 $M$、$K$、$C$ 都是 $n\times n$ 实对称矩阵，所以 $\widetilde{M}$ 和 $\widetilde{K}$ 是 $2n\times 2n$ **实对称**矩阵。这一点后面要用两次——一次证正交性，一次保证共轭成对。

代价也要说清：方程数目从 $n$ 个变成 $2n$ 个，而且 $\widetilde{M}$ 不再是正定的（左上角是零块），它只是对称的。复模态理论的所有"别扭之处"都来源于此。

## 自由振动：复本征值与复模态向量

这一节解决"系统自己振起来是什么样"。先令 $f=0$，方程(2.4.3)变成

$$
\widetilde{M}\dot{q}+\widetilde{K}q=0 \tag{2.4.5}
$$

对常系数线性系统，试解取指数形式：

$$
q=\psi e^{\lambda t} \tag{2.4.6}
$$

这里 $\lambda$ 是**复本征值**（单位 1/s，实部是衰减率、虚部是振荡角频率），$\psi$ 是 $2n$ 维**复本征列向量**，也叫复模态向量。取指数试解的依据是：常系数线性微分方程组解的构造与标量情形一致，$e^{\lambda t}$ 代入后导数只是乘上 $\lambda$，可以把微分方程化为代数方程。

把式(2.4.6)代入式(2.4.5)得 $\lambda\widetilde{M}\psi+\widetilde{K}\psi=0$，即

$$
\widetilde{K}\psi=-\lambda\widetilde{M}\psi \tag{2.4.8}
$$

这是一个**广义本征值问题**：$(\widetilde{K}+\lambda\widetilde{M})\psi=0$ 有非零解要求系数矩阵行列式为零，解出的 $\lambda$ 就是本征值，对应的 $\psi$ 就是本征向量。

$\psi$ 和物理振型 $\varphi$ 的关系需要说清楚。如果位移按 $x=\varphi e^{\lambda t}$ 变化，那么 $\dot{x}=\lambda\varphi e^{\lambda t}$，代回状态变量的定义就得到

$$
\psi=\begin{bmatrix}\lambda\varphi\\ \varphi\end{bmatrix} \tag{2.4.7}
$$

其中 $\varphi$ 是 $n$ 维**位移模态向量**、$\lambda\varphi$ 是**速度模态向量**。注意两者量纲不同（$\varphi$ 是 m，$\lambda\varphi$ 是 m/s），这也印证了上一节说的"上下块量纲不同"。

原文在这里特别指出一个容易数错的地方：$n$ 个自由度给出 $2n$ 个本征值，配 $2n$ 个复本征向量；但每个 $\varphi_j$ 只有 $n$ 个元素，所以这 $2n$ 个 $\varphi_j$ 之间存在 $n$ 个线性关系（本质上就是共轭关系 $\varphi_{2k}=\bar\varphi_{2k-1}$）。结论是：**系统仍然只有 $n$ 阶固有频率**——每对共轭复根的虚部才是固有频率，实部是衰减指数，不是新的频率。

还要强调"共轭成对"这件事的依据：由于 $\widetilde{M}$、$\widetilde{K}$ 是**实**矩阵，本征方程是实系数多项式方程，复根必然共轭成对；相应地，$\psi$ 也共轭成对。这一性质完全依赖于"系统对称且矩阵为实"。如果系统是非对称的（例如含陀螺项、随动载荷），这个结论不再自动成立，本节不涉及这种情况。

最后回到物理含义上：一对共轭本征值 $\lambda=-\alpha\pm \mathrm{i}\omega_d$ 给出一个衰减振荡 $e^{-\alpha t}\cos(\omega_d t)$。阻尼越大 $\alpha$ 越大；阻尼大到一定程度，$\omega_d$ 消失，本征值变成两个负实数，系统不再振荡——这与第一节开头描述的三段式完全对应。

## 复模态的正交性、复模态质量与复模态刚度

这一节解决"能不能解耦"这个核心问题。实模态能解耦靠的是振型对 $M$、$K$ 的加权正交性；复模态要做同样的事，就得找出对应的正交关系。

原文的论证是：因为 $\widetilde{M}$ 和 $\widetilde{K}$ 是实对称矩阵，可以证明存在下面的**复模态正交性**：

$$
\psi_i^{\mathrm{T}}\widetilde{M}\psi_j=0,\qquad
\psi_i^{\mathrm{T}}\widetilde{K}\psi_j=0
\qquad(\lambda_i\neq\lambda_j) \tag{2.4.9}
$$

其中 $i,j=1,2,\cdots,2n$。推导思路（原文只给结论，这里补一句依据）：对 $i$ 和 $j$ 分别写出式(2.4.8)，一个左乘 $\psi_j^{\mathrm{T}}$、一个左乘 $\psi_i^{\mathrm{T}}$，利用 $\widetilde{M}$、$\widetilde{K}$ 的对称性把转置挪过去，两式相减就得到 $(\lambda_i-\lambda_j)\psi_i^{\mathrm{T}}\widetilde{M}\psi_j=0$；只要 $\lambda_i\neq\lambda_j$，括号前的因子就必须为零。这是标准的对称广义本征值问题论证，与实模态正交性的证明是同一套逻辑。

这里需要点明一个概念上的要点，因为读者很容易把左右本征向量搞混。一般的非对称系统里，右本征向量（满足 $A\psi=\lambda\psi$）和左本征向量（满足 $A^{\mathrm{T}}\phi=\lambda\phi$）是两套不同的向量，双正交性写成 $\text{左}_i^{\mathrm{T}}\text{右}_j=0$。但**对称系统**里 $A=A^{\mathrm{T}}$，左右本征向量重合（互为转置），所以式(2.4.9)一个式子就把双正交性说完了。这就是本节标题特意写"对称系统"的原因；非对称系统的复模态理论需要分别处理左右向量，原文在本片段中未展开。

当 $i=j$ 时，正交性式子不为零，定义为

$$
\widetilde{M}_{\mathrm{p}j}=\psi_j^{\mathrm{T}}\widetilde{M}\psi_j,\qquad
\widetilde{K}_{\mathrm{p}j}=\psi_j^{\mathrm{T}}\widetilde{K}\psi_j \tag{2.4.10}
$$

称为**复模态质量**和**复模态刚度**。注意：它们一般不再是实数，而是复数——这正是"复模态"区别于"实模态"的直接体现。

把式(2.4.4)和式(2.4.7)代进去，可以化到只含 $\varphi_j$ 的形式：

$$
\widetilde{M}_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}(2\lambda_jM+C)\varphi_j,\qquad
\widetilde{K}_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}(-\lambda_j^2M+K)\varphi_j \tag{2.4.11}
$$

这两个式子的中间步骤值得写一遍，因为它们是后面**所有数值计算的实际入口**。以第一个为例：

$$
\psi_j^{\mathrm{T}}\widetilde{M}\psi_j
=[\lambda_j\varphi_j^{\mathrm{T}},\ \varphi_j^{\mathrm{T}}]
\begin{bmatrix}0&M\\ M&C\end{bmatrix}
\begin{bmatrix}\lambda_j\varphi_j\\ \varphi_j\end{bmatrix}
=[\lambda_j\varphi_j^{\mathrm{T}},\ \varphi_j^{\mathrm{T}}]
\begin{bmatrix}M\varphi_j\\ \lambda_jM\varphi_j+C\varphi_j\end{bmatrix}
$$

$$
=\lambda_j\varphi_j^{\mathrm{T}}M\varphi_j+\varphi_j^{\mathrm{T}}(\lambda_jM+C)\varphi_j
=\varphi_j^{\mathrm{T}}(2\lambda_jM+C)\varphi_j
$$

依据只是分块矩阵乘法和 $M$ 的对称性（保证 $\varphi^{\mathrm{T}}M\varphi$ 里两个 $\lambda_j$ 项能合并成一个 $2\lambda_j$）。第二个同理，得到 $-\lambda_j^2\varphi^{\mathrm{T}}M\varphi+\varphi^{\mathrm{T}}K\varphi$。

由式(2.4.8)两边左乘 $\psi_j^{\mathrm{T}}$ 可得 $\widetilde{K}_{\mathrm{p}j}=-\lambda_j\widetilde{M}_{\mathrm{p}j}$，于是

$$
\lambda_j=-\frac{\widetilde{K}_{\mathrm{p}j}}{\widetilde{M}_{\mathrm{p}j}} \tag{2.4.12}
$$

这给出状态空间里本征值的读法：$\lambda_j$ 等于复模态刚度与复模态质量之比取负。注意不要把它和单自由度二阶方程里的 $\lambda^2=-K_{\mathrm p j}/M_{\mathrm p j}$ 混淆——后者是二阶问题的本征值平方，前者是一阶状态方程的本征值。复模态质量、刚度是复数，比值仍然是那个复数本征值。

把 $2n$ 个向量排成**复模态矩阵** $\Psi=[\psi_1\ \psi_2\ \cdots\ \psi_{2n}]$，正交性就写成矩阵形式：

$$
\widetilde{M}_{\mathrm{p}}=\Psi^{\mathrm{T}}\widetilde{M}\Psi=\mathrm{diag}(\widetilde{M}_{\mathrm{p}j}),\qquad
\widetilde{K}_{\mathrm{p}}=\Psi^{\mathrm{T}}\widetilde{K}\Psi=\mathrm{diag}(\widetilde{K}_{\mathrm{p}j}) \tag{2.4.13}
$$

两个矩阵都是**对角**的。这一步就是"能解耦"的全部依据。

## 复模态叠加：坐标变换与自由振动响应

现在可以真正解方程了。这一节的逻辑链条是：换坐标 → 方程解耦 → 逐阶求解 → 用初始条件定常数 → 变回物理坐标。

坐标变换取

$$
q=\sum_{j=1}^{2n}\psi_jr_j=\Psi r \tag{2.4.14}
$$

其中 $r^{\mathrm{T}}=[r_1\ r_2\ \cdots\ r_{2n}]$ 称为**复主坐标**（复模态坐标向量）。原文给了一个重要提醒：单独的 $\psi_jr_j$ 叫第 $j$ 阶复主振动，但它本身是复向量，没有直接的物理意义；真正对应第 $k$ 阶实际主振动的是**两个共轭项之和**

$$
\psi_{2k-1}r_{2k-1}+\psi_{2k}r_{2k}\qquad(k=1,2,\cdots,n)
$$

它是实向量。这个"两项配对才是实的"的结构，是复模态理论里最容易出错的地方之一，算例中会反复用到。

把式(2.4.14)代入式(2.4.5)，并左乘 $\Psi^{\mathrm{T}}$，利用式(2.4.13)的对角性得到

$$
\widetilde{M}_{\mathrm{p}}\dot{r}+\widetilde{K}_{\mathrm{p}}r=0 \tag{2.4.15}
$$

即逐分量

$$
\dot{r}_j-\lambda_jr_j=0 \tag{2.4.16}
$$

这里用了 $\lambda_j=-\widetilde{K}_{\mathrm{p}j}/\widetilde{M}_{\mathrm{p}j}$。$2n$ 个方程彼此独立，每个都是一阶线性方程（不是二阶！），解为

$$
r_j=r_{j0}e^{\lambda_jt} \tag{2.4.17}
$$

剩下的事就是用初始条件定 $r_{j0}$。初始状态由初始位移和初始速度组成：

$$
q_0=\begin{bmatrix}\dot{x}_0\\ x_0\end{bmatrix} \tag{2.4.18}
$$

由式(2.4.14)在 $t=0$ 有

$$
q_0=\Psi r_0 \tag{2.4.19}
$$

左乘 $\Psi^{\mathrm{T}}\widetilde{M}$ 得 $\widetilde{M}_{\mathrm{p}}r_0=\Psi^{\mathrm{T}}\widetilde{M}q_0$，于是

$$
r_0=\widetilde{M}_{\mathrm{p}}^{-1}\big(\Psi^{\mathrm{T}}\widetilde{M}q_0\big),
\qquad\text{即}\qquad
r_{j0}=\frac{\psi_j^{\mathrm{T}}\widetilde{M}q_0}{\widetilde{M}_{\mathrm{p}j}} \tag{2.4.20}
$$

原文在这里写的是 $\widetilde{M}_{\mathrm{p}}^{-\mathrm{T}}$；由于 $\widetilde{M}_{\mathrm{p}}$ 是对角矩阵，其逆与逆的转置相同，写成分量形式就是上式，读者不必纠结这个上标。

把 $\psi_j^{\mathrm{T}}\widetilde{M}q_0$ 展开成物理量，用到式(2.4.7)和式(2.4.4)：

$$
\psi_j^{\mathrm{T}}\widetilde{M}q_0
=[\lambda_j\varphi_j^{\mathrm{T}},\ \varphi_j^{\mathrm{T}}]
\begin{bmatrix}M x_0\\ M\dot{x}_0+Cx_0\end{bmatrix}
=\varphi_j^{\mathrm{T}}M\dot{x}_0+\varphi_j^{\mathrm{T}}(\lambda_jM+C)x_0
$$

于是复主坐标为

$$
r_j=\frac{\psi_j^{\mathrm{T}}\widetilde{M}q_0}{\widetilde{M}_{\mathrm{p}j}}e^{\lambda_jt}
=\frac{\varphi_j^{\mathrm{T}}M\dot{x}_0+\varphi_j^{\mathrm{T}}(\lambda_jM+C)x_0}{\widetilde{M}_{\mathrm{p}j}}e^{\lambda_jt} \tag{2.4.21}
$$

这个式子的物理读法很清楚：分子是"初始位移和初始速度在各阶复模态上的投影"，分母是该阶的复模态质量；投影越大、分母越小，这一阶在总响应中的占比就越大。注意分子里的 $\lambda_jM+C$ 这一项说明：初始位移是通过“弹簧与阻尼共同作用”的方式被投影到各阶模态上的，而不像无阻尼情形那样只用刚度振型投影。

把复主坐标代回坐标变换，得到**物理坐标下的自由振动响应**：

$$
q=\sum_{j=1}^{2n}\psi_jr_j=\sum_{j=1}^{2n}\frac{\psi_j\psi_j^{\mathrm{T}}\widetilde{M}q_0}{\widetilde{M}_{\mathrm{p}j}}e^{\lambda_jt} \tag{2.4.22a}
$$

或写成显式含初始位移、初始速度的形式：

$$
q=\sum_{j=1}^{2n}
\begin{bmatrix}\lambda_j\varphi_j\\ \varphi_j\end{bmatrix}
\frac{\varphi_j^{\mathrm{T}}M\dot{x}_0+\varphi_j^{\mathrm{T}}(\lambda_jM+C)x_0}{\widetilde{M}_{\mathrm{p}j}}e^{\lambda_jt} \tag{2.4.22b}
$$

这个结果在结构上与实模态的初值解完全同构：实模态时 $x=\sum_j\varphi_j\,a_j\cos\omega_jt+b_j\sin\omega_jt$，系数由 $\varphi_j^{\mathrm{T}}Mx_0$、$\varphi_j^{\mathrm{T}}M\dot{x}_0$ 决定；现在只是把 $\varphi_j$ 换成 $\psi_j$，把 $e^{\lambda_jt}$ 换掉三角函数，把模态质量换成复模态质量。使用它的前提条件是：$M$、$K$、$C$ 实对称，且各本征值互不相同（否则式(2.4.9)的正交性论证不成立，重根需要另行处理）。

由于 $\lambda_j$ 实部为负，$e^{\lambda_jt}$ 随时间衰减，因此这整个解是**瞬态响应**；只在初始条件引发的自由振动中出现，外部激励去掉后系统就按这个规律逐渐停振。

## 简谐激励下的稳态响应

这一节解决“系统被持续正弦驱动时会怎样”。设激励为 $f=F e^{\mathrm{i}\omega t}$，$F$ 是 $n$ 维力幅向量（实向量或复向量），$\omega$ 是激励角频率（rad/s）。注意这里用了复指数形式，实际物理力取实部。

先求**复模态力**。把 $\widetilde{f}=[0;F]e^{\mathrm{i}\omega t}$ 左乘 $\Psi^{\mathrm{T}}$，用到式(2.4.7)：

$$
P_j=\psi_j^{\mathrm{T}}\begin{bmatrix}0\\ F\end{bmatrix}e^{\mathrm{i}\omega t}
=[\lambda_j\varphi_j^{\mathrm{T}},\ \varphi_j^{\mathrm{T}}]\begin{bmatrix}0\\ F\end{bmatrix}e^{\mathrm{i}\omega t}
=\varphi_j^{\mathrm{T}}F e^{\mathrm{i}\omega t}
$$

也就是说，第 $j$ 阶模态只“看到”激励在它自己那个位移振型 $\varphi_j$ 上的投影，速度部分 $[0;F]$ 的上块为零，所以 $\lambda_j\varphi_j^{\mathrm{T}}$ 那一块根本没出力。这是状态空间写法的一个便利之处。

于是式(2.4.3)解耦后逐个分量为

$$
\dot{r}_j-\lambda_jr_j=\frac{P_j}{\widetilde{M}_{\mathrm{p}j}} \tag{2.4.23}
$$

注意这仍然是一阶方程，等号右边相当于一个幅值为 $\varphi_j^{\mathrm{T}}F$ 的简谐“广义力”除以复模态质量。

设特解

$$
r_{2j}=R_j e^{\mathrm{i}\omega t} \tag{2.4.24}
$$

代入式(2.4.23)，$e^{\mathrm{i}\omega t}$ 两边约掉，得 $(\mathrm{i}\omega-\lambda_j)R_j=\varphi_j^{\mathrm{T}}F/\widetilde{M}_{\mathrm{p}j}$，即

$$
R_j=\frac{\varphi_j^{\mathrm{T}}F}{\widetilde{M}_{\mathrm{p}j}(\mathrm{i}\omega-\lambda_j)}
$$

这就是频域里的“复模态传递系数”。右端分母 $\mathrm{i}\omega-\lambda_j$ 值得单独看：$\lambda_j=-\alpha_j+\mathrm{i}\omega_{dj}$（实部为负），所以

$$
\mathrm{i}\omega-\lambda_j=\alpha_j+\mathrm{i}(\omega-\omega_{dj})
$$

当 $\omega\approx\omega_{dj}$（激励频率接近该阶固有频率）时，其模长最小，$R_j$ 幅值最大——这就是复模态框架下的“共振”。但与无阻尼情形不同，由于 $\alpha_j>0$，分母**永远不会真正为零**，因此有阻尼系统的共振峰是有限高的。只有 $\alpha_j\to0$（无阻尼极限）时才会发散。这个结论要求阻尼正定，也就是系统确实耗能。

方程(2.4.23)的通解是特解加齐次通解：

$$
r_j=r_{j0}e^{\lambda_jt}+R_je^{\mathrm{i}\omega t} \tag{2.4.25}
$$

若取零初始条件，由 $r_j(0)=0$ 得 $r_{j0}=-R_j$，于是

$$
r_j=R_j\big(e^{\mathrm{i}\omega t}-e^{\lambda_jt}\big) \tag{2.4.26}
$$

这个式子把两类成分分得很清楚：$R_je^{\mathrm{i}\omega t}$ 是**稳态响应**，与激励同频；$-R_je^{\lambda_jt}$ 是**瞬态响应**，频率是该阶固有频率、按 $e^{-\alpha_jt}$ 衰减。因为阻尼正定，后者随时间消失，工程上通常只保留前者。这一步“忽略瞬态”不是无条件成立的：如果阻尼很小或者观察时间很短，瞬态项不能丢。

只保留稳态项，由坐标变换得

$$
q=\sum_{j=1}^{2n}\psi_jR_je^{\mathrm{i}\omega t} \tag{2.4.27a}
$$

或显式写成

$$
q=\sum_{j=1}^{2n}
\begin{bmatrix}\lambda_j\varphi_j\\ \varphi_j\end{bmatrix}
\frac{\varphi_j^{\mathrm{T}}F}{\widetilde{M}_{\mathrm{p}j}(\mathrm{i}\omega-\lambda_j)}e^{\mathrm{i}\omega t} \tag{2.4.27b}
$$

结构与单自由度受迫振动 $x=\frac{F/k}{1-\bar\omega^2+\mathrm{i}2\zeta\bar\omega}e^{\mathrm{i}\omega t}$ 完全平行：分子是“广义力幅”，分母是“广义阻抗”。差别只是这里每一项的 $\widetilde{M}_{\mathrm{p}j}$、$\lambda_j$ 都是复数，叠加时各阶之间不再是简单同相或反相。

## 一般激励：卷积形式的响应

这一节把简谐激励推广到任意 $f(t)$。此时复模态力为 $P_j=\varphi_j^{\mathrm{T}}f$（是时间的函数），解耦方程仍是式(2.4.23)，齐次解仍是式(2.4.21)。非齐次项的处理依据是**常数变易法**（等价于冲激响应卷积）：一阶方程 $\dot{r}-\lambda r=g(t)$ 的解为

$$
r_{2j}=\frac{1}{\widetilde{M}_{\mathrm{p}j}}\int_0^tP_je^{\lambda_j(t-\tau)}\,\mathrm{d}\tau \tag{2.4.28}
$$

注意原文这里把 $P_j$ 写在积分号内，应理解为 $P_j(\tau)=\varphi_j^{\mathrm{T}}f(\tau)$——积分变量是 $\tau$，$P_j$ 必须随 $\tau$ 取值，否则积分没有意义。另外通用做法中 $r_{2j}$ 是零初值下的受迫响应，因此积分下限取 $0$。

因此通解为

$$
r_j=\frac{\psi_j^{\mathrm{T}}\widetilde{M}q_0}{\widetilde{M}_{\mathrm{p}j}}e^{\lambda_jt}
+\frac{1}{\widetilde{M}_{\mathrm{p}j}}\int_0^tP_je^{\lambda_j(t-\tau)}\,\mathrm{d}\tau \tag{2.4.29}
$$

第一项是初始条件引起的自由振动（瞬态），第二项是激励引起的响应。经坐标变换回到物理坐标：

$$
q=\sum_{j=1}^{2n}\frac{\psi_j}{\widetilde{M}_{\mathrm{p}j}}
\left(
\psi_j^{\mathrm{T}}\widetilde{M}q_0\,e^{\lambda_jt}
+\varphi_j^{\mathrm{T}}\int_0^tf(\tau)e^{\lambda_j(t-\tau)}\,\mathrm{d}\tau
\right) \tag{2.4.30}
$$

这是同时考虑初始条件和任意激励的完整响应。它是本片段里**最一般**的结果：前面式(2.4.22)是它令 $f=0$ 的特例，式(2.4.27)是它令 $f$ 为简谐、并抛弃瞬态项后的特例。适用范围是线性、常系数、对称系统，且各本征值互异。

## 算例：同一系统在比例阻尼与非比例阻尼下的差别

这一节用原文的例 2.4.1 把上面所有公式走一遍。它的价值在于：同一个结构、同一组 $m,k$，只改阻尼分布，结果的性质就完全不同。

**系统描述。** 两自由度系统，$m=1$、$k=9$、$c=1$。运动方程为

$$
\begin{bmatrix}m&0\\0&m\end{bmatrix}
\begin{bmatrix}\ddot{x}_1\\ \ddot{x}_2\end{bmatrix}
+\begin{bmatrix}c_1+c_2&-c_2\\ -c_2&c_2+c_3\end{bmatrix}
\begin{bmatrix}\dot{x}_1\\ \dot{x}_2\end{bmatrix}
+\begin{bmatrix}2k&-k\\ -k&2k\end{bmatrix}
\begin{bmatrix}x_1\\ x_2\end{bmatrix}=0 \tag{a}
$$

初始条件为 $x_0^{\mathrm{T}}=[1\ \ 0]$、$\dot{x}_0^{\mathrm{T}}=[0\ \ 0]$。刚度矩阵给出两个无阻尼固有频率：$\omega_1^2=k/m=9$、$\omega_2^2=3k/m=27$，即 $\omega_1=3$、$\omega_2=3\sqrt3\approx5.196$ rad/s。状态变量取 $q=[\dot{x}_1\ \dot{x}_2\ \ x_1\ \ x_2]^{\mathrm{T}}$。

**（1）比例阻尼：$c_1=c_2=c_3=c$。** 此时 $C=\begin{bmatrix}2c&-c\\ -c&2c\end{bmatrix}$，与 $K$ 成比例（只差常数因子），属于比例阻尼，用实模态就能解。原文故意仍用复模态的理论来算，是为了验证两者一致。

本征方程为

$$
(m\lambda^2+3c\lambda+3k)(m\lambda^2+c\lambda+k)=0
$$

注意它**已经因式分解成两个二次因子**——这正是比例阻尼的特征：本征问题退化为两个独立的单自由度问题，每个自由度一个“模态阻尼比”。解为

$$
\lambda_{1,2}=-\xi\omega\pm\mathrm{i}\omega\sqrt{1-\xi^2},\qquad
\lambda_{3,4}=-3\xi\omega\pm\mathrm{i}\omega\sqrt{3(1-3\xi^2)} \tag{c}
$$

其中 $\xi=\dfrac{c}{2m\omega}$、$\omega^2=\dfrac{k}{m}$。这里要说明记号：原文用 $\xi$ 表示阻尼比，按本学科标准记号即 $c/(2\sqrt{mk})$；因为 $\omega=\sqrt{k/m}$，所以 $\dfrac{c}{2m\omega}=\dfrac{c}{2\sqrt{mk}}$，两种写法等价。代入 $m=1,k=9,c=1$ 得 $\omega=3$、$\xi=1/6$，于是

$$
\lambda_{1,2}=-0.5\pm\mathrm{i}2.9580,\qquad
\lambda_{3,4}=-1.5\pm\mathrm{i}4.9749
$$

这里有一个值得注意的**条件**：第二阶那个因子里的阻尼比是 $3\xi=0.5$，还小于 1，所以仍是欠阻尼、有虚部。如果 $3\xi^2>1$（本例中即 $c$ 大到某值），第二阶就变成两个负实根，不再振荡，式(c)的写法本身就不再适用。这说明同一个系统的不同阶可以有不同“模态阻尼比”，甚至有的振荡、有的不振荡。

对应的本征向量为

$$
\psi_{1,2}=\begin{bmatrix}\lambda_{1,2}\\ \lambda_{1,2}\\ 1\\ 1\end{bmatrix},\qquad
\psi_{3,4}=\begin{bmatrix}-\lambda_{3,4}\\ \lambda_{3,4}\\ -1\\ 1\end{bmatrix} \tag{d}
$$

复模态质量按式(2.4.11)算：$\widetilde{M}_{\mathrm{p}j}=\varphi_j^{\mathrm{T}}\begin{bmatrix}2+2\lambda_j&-1\\ -1&2+2\lambda_j\end{bmatrix}\varphi_j$，得

$$
\widetilde{M}_{\mathrm{p}1,\mathrm{p}2}=2+4\lambda_{1,2}=\pm\mathrm{i}11.83,\qquad
\widetilde{M}_{\mathrm{p}3,\mathrm{p}4}=6+4\lambda_{3,4}=\pm\mathrm{i}19.90
$$

**复模态质量是纯虚数**，这是比例阻尼的标志性特征（后文会解释它的含义）。再看 $\varphi_{1,2}=[1\ \ 1]^{\mathrm{T}}$、$\varphi_{3,4}=[-1\ \ 1]^{\mathrm{T}}$：分量的相位完全相同或相差 $\pi$，全是实数方向。于是第 $k$ 阶实际主振动 $\psi_{2k-1}r_{2k-1}+\psi_{2k}r_{2k}$ 中两个自由度要么同相、要么反相，同时过平衡位置、同时到峰值。例如第二阶实际主振动为

$$
\varphi_3r_3+\varphi_4r_4=-\mathrm{e}^{-1.5t}\begin{bmatrix}-1\\ 1\end{bmatrix}\big[0.5\cos(4.9749t)+0.1508\sin(4.9749t)\big]
$$

两个自由度的幅值相同、方向相反，节点（这里是中点）位置固定——这就是**驻波**，与实模态完全一致。

**（2）非比例阻尼：$c_1=c_2=c$、$c_3=2c$。** 此时 $C=\begin{bmatrix}2c&-c\\ -c&3c\end{bmatrix}$，不再与 $M$、$K$ 成比例，实模态无法解耦，只能用复模态。

本征值由四阶行列式为零解出：

$$
\lambda_{1,2}=-0.7536\pm\mathrm{i}2.9270,\qquad
\lambda_{3,4}=-1.7464\pm\mathrm{i}4.8529
$$

复模态质量为 $\widetilde{M}_{\mathrm{p}1,\mathrm{p}2}=-2.0767\pm\mathrm{i}11.3590$、$\widetilde{M}_{\mathrm{p}3,\mathrm{p}4}=4.7927\pm\mathrm{i}16.8749$——**既有实部又有虚部，不再是纯虚数**。

关键差别在模态向量上：

$$
\psi_{1,2}=\begin{bmatrix}-1.2653\pm\mathrm{i}2.7970\\ -0.7536\pm\mathrm{i}2.9270\\ 1.0006\pm\mathrm{i}0.1747\\ 1\end{bmatrix},
\qquad
\psi_{3,4}=\begin{bmatrix}\cdots\\ \cdots\\ -0.8895\pm\mathrm{i}0.2654\\ 1\end{bmatrix}
$$

各分量的实部与虚部比例不同，意味着各自由度的位移之间**存在相位差**。表现为：第一阶实际主振动为

$$
\varphi_1r_1+\varphi_2r_2=\mathrm{e}^{-0.7536t}
\begin{bmatrix}0.5540\cos(2.9270t)-0.0420\sin(2.9270t)\\ 0.4382\cos(2.9270t)+0.2136\sin(2.9270t)\end{bmatrix}
$$

第二阶类似。每个分量都是“余弦 + 正弦”的混合，而且两个自由度的混合比例不同，因此它们的相位差既不是 $0$ 也不是 $\pi$。物理后果是：**两个质点不再同时达到位移峰值，也不再同时通过静平衡位置，节点位置随时间移动**——这就是原文所说的**行波**性质，图 2.4.2 画的就是这个现象。

把两种情形并列对照，差别一目了然：

| 项目 | 比例阻尼 | 非比例阻尼 |
|---|---|---|
| 实模态能否使用 | 能，与复模态结果一致 | 不能，只能用复模态 |
| 复模态质量 | 纯虚数 | 一般复数 |
| 同阶内各自由度相位 | 相同或差 $\pi$ | 互不相同 |
| 节点 | 固定 | 随时间移动 |
| 主振动形态 | 驻波 | 行波 |

**（3）简谐激励（例 2.4.2）。** 设 $f^{\mathrm{T}}=[F_1\ \ 0]e^{\mathrm{i}\omega t}$，直接套式(2.4.27b)。比例阻尼情形下，把本征值和复模态质量代入后，两项共轭模态合并，分母化成熟悉的实数形式：

$$
\varphi_1r_1+\varphi_2r_2=\begin{bmatrix}1\\ 1\end{bmatrix}\frac{0.5F_1e^{\mathrm{i}\omega t}}{9-\omega^2+\mathrm{i}\omega},
\qquad
\varphi_3r_3+\varphi_4r_4=\begin{bmatrix}-1\\ 1\end{bmatrix}\frac{-0.5F_1e^{\mathrm{i}\omega t}}{27-\omega^2+\mathrm{i}3\omega}
$$

分母正是 $k-\omega^2+\mathrm{i}c\omega$ 的标准单自由度阻抗，两阶各自对应一个固有频率（$9$ 和 $27$ 对应 $\omega_1^2$、$\omega_2^2$）。由此可以读出极限行为：$\omega\to0$ 时第一阶趋于静位移 $0.5F_1/9$，高频 $\omega\gg\omega_2$ 时位移按 $-1/\omega^2$ 趋于零，惯性占主导。还可以验证：速度响应是位移响应乘 $\mathrm{i}\omega$，所以两者相位差恒为 $\pi/2$——这是无阻尼和比例阻尼系统的共同特征。

非比例阻尼情形下，复主坐标写成带相位角的复数形式：

$$
r_{1,2}=\frac{0.4891F_1e^{\mathrm{i}(\omega t\mp170^\circ)}}{0.7536+\mathrm{i}(\omega\mp2.9270)},
\qquad
r_{3,4}=\frac{0.1937F_1e^{\mathrm{i}(\omega t\pm163.4^\circ)}}{-1.7464+\mathrm{i}(\omega\mp4.8529)}
$$

此时物理坐标的稳态位移与速度（$\dot{r}_j=\lambda_jr_j$）之间**相位差不再是 $\pi/2$**。这是非比例阻尼与比例阻尼、无阻尼系统在频域上最直接的分辨依据，也是实验上判断阻尼是否属于比例类型的一个思路。需要注意，例中 $F_1$ 的相位直接相乘进 $\mathrm{i}(\omega t\pm163.4^\circ)$，说明各阶之间存在不同的相移。

## 几个容易混淆的地方

**实模态还是复模态？** 判据只有一个：$C$ 能否被无阻尼实振型对角化（比例阻尼）。能，则实模态够用，主振动是驻波、节点固定；不能，则必须上复模态，主振动是行波、节点漂移。注意“$M$、$K$、$C$ 都是对称矩阵”不等于“比例阻尼”——本例的 $C=\begin{bmatrix}2c&-c\\ -c&3c\end{bmatrix}$ 明明是对称的，却不是比例的。对称性保证的是复模态正交性成立，不保证实模态可用。

**$\varphi$ 和 $\psi$ 别搞混。** $\varphi$ 是 $n$ 维**位移模态向量**，只描述各自由度的位移的比例关系；$\psi=[\lambda\varphi;\varphi]$ 是 $2n$ 维**复模态向量**，同时含速度和位移。后者绝不是把前者补零，而是要把 $\varphi$ 乘上 $\lambda$ 放到上半块。忘了这个 $\lambda$，复模态质量就会被算成 $\varphi^{\mathrm{T}}C\varphi$ 之类错误的形式。

**单个 $\psi_jr_j$ 不等于一阶主振动。** $\psi_j$ 是复向量，$r_j$ 也是复的，乘起来仍是复数，没有物理意义。真正对应第 $k$ 阶实际主振动的是共轭配对的两项之和 $\psi_{2k-1}r_{2k-1}+\psi_{2k}r_{2k}$，它才是实向量。算例中所有“实际主振动”都是这么配出来的。这一点在实模态理论里不会遇到，因为实振型天然是实的。

**左本征向量和右本征向量。** 一般非对称系统的双正交性写成“左向量转置乘右向量为零”，左右是两套独立的向量。本节处理的对称系统（$M,K,C$ 实对称）里 $\widetilde{M}$、$\widetilde{K}$ 也对称，左右本征向量重合，式(2.4.9)一个式子同时充当左右两种正交关系。所以看到“双正交性”时，先确认系统是否对称——非对称系统的复模态理论需要单独建立，本片段未涉及。

**状态变量和物理坐标。** $x$ 是 $n$ 维位移，单位 m；$q$ 是 $2n$ 维，前 $n$ 个是速度（m/s）、后 $n$ 个是位移（m）。所有“模态质量”“模态刚度”的数值都是在 $q$ 上定义的，量纲与实模态的 $m_j=\varphi_j^{\mathrm{T}}M\varphi_j$ 不同，不要跨体系比较大小。

**“模态质量”不是质量。** 比例阻尼下它可以是纯虚数（本例 $\pm\mathrm{i}11.83$），复数当然不能被理解为“质量大小”。它的作用只是归一化系数，真正有意义的是比值 $\lambda_j=-\widetilde{K}_{\mathrm{p}j}/\widetilde{M}_{\mathrm{p}j}$。

## 适用范围与结论的条件

把本片段用到的全部前提集中列出，避免误用：

1. **线性、常系数、黏性阻尼**。$M\ddot{x}+C\dot{x}+Kx=f$ 这一形式本身已排除了非线性阻尼、干摩擦、参数激励（$M$、$K$ 随时间变）等情形。
2. **对称系统**。$M$、$K$、$C$ 均为实对称矩阵，这是式(2.4.9)正交性成立的根据。通常还要求 $M$ 正定、$K$ 半正定、$C$ 正定（正定阻尼保证本征值实部为负、响应衰减）。
3. **本征值互异**。正交性只在 $\lambda_i\neq\lambda_j$ 时成立；重根情形需要另行处理，原文未展开。
4. **共轭成对、只有 $n$ 阶固有频率**。这条依赖矩阵实对称，不能推广到非对称系统。
5. **复模态理论对比例阻尼也适用**，此时结果与实模态一致（本例已验证），但复模态质量退化为纯虚数。反过来，实模态理论对非比例阻尼**不适用**。
6. **稳态响应需抛弃瞬态**。式(2.4.27)是式(2.4.26)丢掉 $R_je^{\lambda_jt}$ 之后的结果，依据是 $\mathrm{Re}\,\lambda_j<0$ 使该项衰减。阻尼很小或时间很短时不能丢。
7. **共振不发散是有阻尼的结论**。分母 $\mathrm{i}\omega-\lambda_j$ 含正实部 $\alpha_j$，只有 $\alpha_j\to0$ 时才趋于无穷。
8. **模态叠加取满 $2n$ 项**。复模态的“模态数”是 $2n$，不是 $n$；要截断必须说明依据，且截断后一般不能保持原精度。原文在本片段中没有讨论模态截断的判据。

一句话概括本片段的逻辑主线：非比例阻尼使主振动的节点失去固定性，实模态的驻波图像失效；把方程升到 $2n$ 维状态空间后，$\widetilde{M}$、$\widetilde{K}$ 仍是对称矩阵，于是正交性、解耦、叠加这一整套流程照旧成立，只是所有量都变成复数；把共轭成对的两项加起来，得到的才是实的、能对应实际运动的行波型主振动。

## §2.4.2 这一节面对的是哪一类系统

前面几节讨论的多自由度系统，默认了一个很“舒服”的前提：质量矩阵 $\boldsymbol M$、刚度矩阵 $\boldsymbol K$、阻尼矩阵 $\boldsymbol C$ 都是对称矩阵。对称带来一个巨大好处——本征向量（振型）对 $\boldsymbol M$、$\boldsymbol K$ 正交，于是可以用一组实振型把耦合的方程组拆成一个个独立的单自由度方程。

本节要处理的是把这个前提打破之后的情形。教材先说清楚它在工程上并不罕见：

- 大型火箭的薄壁燃料储箱、海上平台、船舶、管道系统，都存在**流固耦合**问题。如果选择流体的**压力**作为流体侧的未知量，得到的流固耦合矩阵方程就是不对称的。
- 轴、旋翼等旋转机械中，由**科里奥利加速度**产生的科里奥利力，对应的是**反对称矩阵**（原文拼作 Goriolis，即 Coriolis）。

也就是说，不对称性往往来自两类因素：一类是“两种不同物理量耦合在一起”（压力—位移），一类是“与速度相关、方向垂直于速度的力”（陀螺效应）。这也是为什么不对称矩阵常常出现在 $\boldsymbol M$、$\boldsymbol K$、$\boldsymbol C$ 中的某一个上，而不是三个同时出现。

**本节要解决的问题因此很明确：如果 $\boldsymbol M$、$\boldsymbol K$、$\boldsymbol C$ 中至少有一个不对称，前面那套“实振型 + 正交性 + 模态叠加”的方法还能不能用？如果不能，要换成什么？**

第一个结论就是定义本身：**非对称系统，指 $\boldsymbol M$、$\boldsymbol K$、$\boldsymbol C$ 等结构矩阵中至少有一个不是对称矩阵。** 记号上，本节把状态空间形式的两个系数矩阵记作 $\tilde{\boldsymbol M}$ 和 $\tilde{\boldsymbol K}$（它们是原方程经过状态变量代换后得到的 $2n\times 2n$ 矩阵，式 (2.4.1)~(2.4.4)，本片段没有重复写出；只需知道它们已经把 $\boldsymbol M$、$\boldsymbol C$、$\boldsymbol K$ 一起吸收了）。原系统方程形式与对称系统完全相同，但由于 $\boldsymbol K$、$\boldsymbol M$、$\boldsymbol C$ 不对称，$\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}$ 一般也不对称。

第二个结论是本节的关键判断：**不对称并不推翻整套方法，只是需要同时引入两种本征向量。** 原系统与它的转置系统不再是同一个系统，但“复模态理论”仍然适用；响应分析的方法与对称系统“类似”，只是每个环节都要多带一套左本征向量。教材明确划定了本节的讨论范围：只做**自由振动**和**简谐激励下的受迫振动**；至于一般激励，教材说“仿照对称系统的有关方法”即可，不再赘述。

> 记号提醒：$n$ 个自由度的系统，化成状态空间形式后未知量有 $2n$ 个（位移与速度），所以本征值和本征向量各有 $2n$ 个，求和号一律从 $1$ 到 $2n$。状态向量排列为 $\boldsymbol q=[\dot{\boldsymbol x};\ \boldsymbol x]$，**速度在前、位移在后**，这一点从初始条件 $\boldsymbol q_0^{\mathrm T}=[\dot{\boldsymbol x}_0\ \ \boldsymbol x_0]$ 可以看出，后面读公式时要用到。

## 为什么不对称就必须准备“两套”本征向量

在对称系统里，我们只解一个本征问题

$$\boldsymbol K\boldsymbol\varphi=\omega_0^2\boldsymbol M\boldsymbol\varphi$$

得到实振型 $\boldsymbol\varphi$ 就够了。原因是对称矩阵的“左本征向量”和“右本征向量”是同一个东西，一个 $\boldsymbol\varphi$ 可以同时充当两边。

不对称之后，这件事不再成立。为了把这一点说清楚，教材引入了一个标准工具：**伴随方程**。

对自由振动方程（令激励 $\boldsymbol f=\boldsymbol 0$）

$$\tilde{\boldsymbol M}\dot{\boldsymbol q}+\tilde{\boldsymbol K}\boldsymbol q=\boldsymbol 0 \tag{2.4.31}$$

定义它的伴随方程为

$$\tilde{\boldsymbol M}^{\mathrm T}\dot{\boldsymbol q}+\tilde{\boldsymbol K}^{\mathrm T}\boldsymbol q=\boldsymbol 0 \tag{2.4.32}$$

等价地可以写成行向量的形式

$$\dot{\boldsymbol q}^{\mathrm T}\tilde{\boldsymbol M}+\boldsymbol q^{\mathrm T}\tilde{\boldsymbol K}=\boldsymbol 0 \tag{2.4.33}$$

（(2.4.33) 就是 (2.4.32) 两边取转置：$\dot{\boldsymbol q}^{\mathrm T}(\tilde{\boldsymbol M}^{\mathrm T})^{\mathrm T}=\dot{\boldsymbol q}^{\mathrm T}\tilde{\boldsymbol M}$，$\boldsymbol q^{\mathrm T}(\tilde{\boldsymbol K}^{\mathrm T})^{\mathrm T}=\boldsymbol q^{\mathrm T}\tilde{\boldsymbol K}$。这个“转置一下就是另一条方程”的动作，正是非对称系统全部麻烦与全部办法的来源。）

由此给出一个分类：

- 如果伴随方程与原方程**实质上是同一个方程**，称系统为**自伴随系统**；
- 否则称为**非自伴随系统**。

教材指出：**对称系统一定是自伴随系统**（因为 $\tilde{\boldsymbol M}^{\mathrm T}=\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}^{\mathrm T}=\tilde{\boldsymbol K}$，两式重合）。而本节的非对称系统，一般属于非自伴随系统——它的“另一半信息”藏在伴随方程里，必须单独取出来。

**物理图像**：可以把它想成“同一台机器有两种读法”。原方程告诉你在给定状态下系统怎么演化；伴随方程告诉你“什么样的初始状态组合会被系统保留或放大”。对对称系统，这两种读法是同一件事；对非对称系统，它们是两套不同的“镜片”，缺一套就拼不出完整解。

## 左本征向量与右本征向量

这一小节解决的是：这两套镜片具体怎么算出来。

**右本征问题的来历。** 设 (2.4.31) 有指数形式的解

$$\boldsymbol q=\boldsymbol\psi\,\mathrm e^{\lambda_{\mathrm r}t}$$

其中下标 $\mathrm r$ 表示 right（右），$\lambda_{\mathrm r}$ 是本征值（单位 $\mathrm{s^{-1}}$，一般是复数，实部决定增长或衰减、虚部决定振荡快慢），$\boldsymbol\psi$ 是待定的常向量（与 $\boldsymbol q$ 同维，$2n$ 维）。代入 (2.4.31)，$\dot{\boldsymbol q}=\lambda_{\mathrm r}\boldsymbol\psi \mathrm e^{\lambda_{\mathrm r}t}$，消掉公因子 $\mathrm e^{\lambda_{\mathrm r}t}$，得

$$(\tilde{\boldsymbol M}\lambda_{\mathrm r}+\tilde{\boldsymbol K})\boldsymbol\psi=\boldsymbol 0 \tag{2.4.34}$$

线性代数里把满足它的非零 $\boldsymbol\psi$ 称为**右本征向量**。要有非零解，系数矩阵必须奇异，于是得到本征方程

$$\det(\tilde{\boldsymbol M}\lambda_{\mathrm r}+\tilde{\boldsymbol K})=0 \tag{2.4.35}$$

这是一个关于 $\lambda_{\mathrm r}$ 的 $2n$ 次代数方程，解出 $2n$ 个本征值。

**左本征问题的来历。** 同样地，设伴随方程 (2.4.33) 有解 $\boldsymbol q=\boldsymbol\chi\,\mathrm e^{\lambda_{\mathrm l}t}$（下标 $\mathrm l$ 表示 left），代入后消去指数因子，得

$$\boldsymbol\chi^{\mathrm T}(\lambda_{\mathrm l}\tilde{\boldsymbol M}+\tilde{\boldsymbol K})=\boldsymbol 0 \tag{2.4.36}$$

等价地写成列向量的形式

$$(\tilde{\boldsymbol M}\lambda_{\mathrm l}+\tilde{\boldsymbol K})^{\mathrm T}\boldsymbol\chi=\boldsymbol 0 \tag{2.4.37}$$

满足它的非零 $\boldsymbol\chi$ 称为**左本征向量**（原文此处排版把 $\boldsymbol\chi$ 误印成 $x$，但含义是左本征向量，下文一律用 $\boldsymbol\chi$）。对应的本征方程为

$$\det(\tilde{\boldsymbol M}\lambda_{\mathrm l}+\tilde{\boldsymbol K})^{\mathrm T}=0 \tag{2.4.38}$$

**关键一步：两边本征值完全相同。** 比较 (2.4.35) 与 (2.4.38)，一个矩阵的行列式等于其转置的行列式，所以两个本征行列式是同一个多项式：$\det(\tilde{\boldsymbol M}\lambda+\tilde{\boldsymbol K})^{\mathrm T}=\det(\tilde{\boldsymbol M}\lambda+\tilde{\boldsymbol K})$。因此 (2.4.34) 与 (2.4.36) 的**复本征值集合完全一样**，教材不再区分左右，统一记作 $\lambda$。把第 $i$ 个右本征解记作 $(\lambda_i,\boldsymbol\psi_i)$，第 $j$ 个左本征解记作 $(\lambda_j,\boldsymbol\chi_j)$。

这里要建立一个正确的直觉：**非对称系统的“本征值”只有一套，“本征向量”有两套。** 频率信息（$\lambda$ 的虚部）是系统本身的属性，不因左右而变；但“振动形态”这件事要分左右两种描述，因为系统不能再被一个正交振型基对角化。

## 左右正交性（双正交性）：怎么推出来的

这一小节解决的是：既然有两套向量，它们之间是什么关系？答案是它们彼此正交，而且这种正交性是后面能“解耦”的唯一依据。

由 (2.4.34) 和 (2.4.36) 分别移项，对任意右本征解与左本征解可写

$$-\lambda_i\tilde{\boldsymbol M}\boldsymbol\psi_i=\tilde{\boldsymbol K}\boldsymbol\psi_i \tag{2.4.39}$$

$$-\lambda_j\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}=\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K} \tag{2.4.40}$$

接着做“交叉相乘”：

- 用 $\boldsymbol\chi_j^{\mathrm T}$ **前乘** (2.4.39)：$-\lambda_i\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\psi_i$　(2.4.41)
- 用 $\boldsymbol\psi_i$ **后乘** (2.4.40)：$-\lambda_j\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\psi_i$　(2.4.42)

两式右边完全相同（都是同一个标量 $\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\psi_i$），所以 (2.4.41) 减去 (2.4.42) 得

$$(\lambda_j-\lambda_i)\,\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=0$$

只要 $\lambda_i\neq\lambda_j$，括号前因子不为零，就必然是

$$\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=0 \qquad (\lambda_i\neq\lambda_j) \tag{2.4.43a}$$

$$\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\psi_i=0 \qquad (\lambda_i\neq\lambda_j) \tag{2.4.43b}$$

这就是**左右本征向量的正交条件**，也叫双正交关系。

**与对称系统的对照（这是最容易混的地方）：**

| 项目 | 对称系统 | 非对称（非自伴随）系统 |
|---|---|---|
| 本征向量 | 一套实振型 $\boldsymbol\varphi_i$ | 右 $\boldsymbol\psi_i$、左 $\boldsymbol\chi_i$ 两套 |
| 正交性 | $\boldsymbol\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol\varphi_i=0$ | $\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=0$ |
| 两侧用什么 | 同一个 $\boldsymbol\varphi$ 可左右通用 | 左乘必须用左向量、右乘必须用右向量 |
| 适用条件 | 阻尼比例或对 $\boldsymbol M$ 正交 | 本征值互异（$\lambda_i\neq\lambda_j$） |

也就是说，非对称系统里**不能**写成 $\boldsymbol\psi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_i=0$（两个右向量之间一般不正交），也**不能**用 $\boldsymbol\chi$ 去乘右向量。一旦混用，“解耦”就失败，得到的方程仍然是耦合的。

## 归一化、模态质量与模态刚度

正交只在 $i\neq j$ 时给出零。当 $i=j$ 时这个量不为零，正好可以用作归一化常数。教材定义

$$\tilde M_{\mathrm p j}=\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_j,\qquad \tilde K_{\mathrm p j}=\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\psi_j \tag{2.4.44}$$

下标 $\mathrm p$ 是“第 $j$ 个模态（principal/modal）”的意思；$\tilde M_{\mathrm p j}$ 与 $\tilde K_{\mathrm p j}$ 的地位相当于对称系统里的模态质量 $m_j$ 与模态刚度 $k_j$：它们是**标量**，量纲由 $\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}$ 与向量的归一化方式共同决定（若按教材惯例把本征向量归一化，则 $\tilde M_{\mathrm p j}$ 可视为单位量纲，$\tilde K_{\mathrm p j}$ 与 $\lambda_j$ 同量纲）。它们的物理意义是“第 $j$ 个复模态所携带的等效惯性（或等效刚度）权重”，分母出现它，相当于对称系统里把方程除以模态质量。

由 (2.4.41) 或 (2.4.42)（取 $i=j$）立刻得到本征值的一个简洁表达

$$\lambda_j=-\frac{\tilde K_{\mathrm p j}}{\tilde M_{\mathrm p j}} \tag{2.4.45}$$

这个式子非常好用：它把“本征值”重新解释为**模态刚度与模态惯性之比的负值**，形式上与单自由度里 $\lambda=\pm\,\mathrm i\omega_0$、$\omega_0^2=k/m$ 的精神一致。注意 $\tilde M_{\mathrm p j}$、$\tilde K_{\mathrm p j}$ 一般是复数（因为 $\boldsymbol\psi$、$\boldsymbol\chi$ 是复向量），所以 $\lambda_j$ 一般是复数，其**实部符号**才是判断稳定与否的依据（见下文）。

把 $2n$ 个本征向量按列排成矩阵：

$$\boldsymbol\Psi=[\boldsymbol\psi_1\ \ \boldsymbol\psi_2\ \ \cdots\ \ \boldsymbol\psi_{2n}],\qquad \boldsymbol\Xi=[\boldsymbol\chi_1\ \ \boldsymbol\chi_2\ \ \cdots\ \ \boldsymbol\chi_{2n}]$$

（原文第一个矩阵排版成小写 $\psi$，按上下文应为右本征向量矩阵 $\boldsymbol\Psi$；$\boldsymbol\Xi$ 为左本征向量矩阵。）于是正交关系可以整体写成矩阵形式

$$\tilde{\boldsymbol M}_{\mathrm p}=\boldsymbol\Xi^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\Psi=\mathrm{diag}(\tilde M_{\mathrm p j}) \tag{2.4.46a}$$

$$\tilde{\boldsymbol K}_{\mathrm p}=\boldsymbol\Xi^{\mathrm T}\tilde{\boldsymbol K}\boldsymbol\Psi=\mathrm{diag}(\tilde K_{\mathrm p j}) \tag{2.4.46b}$$

**这两行是全节的技术核心**：一个非对称矩阵 $\tilde{\boldsymbol M}$，用“左向量在前、右向量在后”夹一下，就变成了对角矩阵。对称系统的对应结论是 $\boldsymbol\Phi^{\mathrm T}\boldsymbol M\boldsymbol\Phi=\mathrm{diag}(m_j)$，区别只在于夹在两边的是两套不同的向量。

## 复模态坐标变换与自由振动响应

有了 (2.4.46)，就能把耦合方程拆开。这一步解决的问题是：**给定初始状态，如何写出任意时刻的自由振动。**

坐标变换仍然只用右本征向量（因为解本身是右本征向量的线性组合）：

$$\boldsymbol q=\sum_{j=1}^{2n}\boldsymbol\psi_j r_j=\boldsymbol\Psi\boldsymbol r \tag{2.4.47}$$

这里 $r_j$ 称为**复模态坐标**（也称主坐标），是标量、复数、随时间变化；它表示“第 $j$ 个复模态被激发了多少”。$\boldsymbol\Psi$ 的作用是把 $2n$ 个模态坐标换算回物理状态。

把 (2.4.47) 代入 (2.4.31)，再**前乘** $\boldsymbol\Xi^{\mathrm T}$（这里必须用左本征向量矩阵去乘，才能触发 (2.4.46) 的对角化）：

$$\tilde{\boldsymbol M}_{\mathrm p}\dot{\boldsymbol r}+\tilde{\boldsymbol K}_{\mathrm p}\boldsymbol r=\boldsymbol 0 \tag{2.4.48a}$$

由于两个系数矩阵都是对角的，这其实是 $2n$ 个互不耦合的一阶方程：

$$\dot r_j-\lambda_j r_j=0 \tag{2.4.48b}$$

（这里 $\dot r_j-\lambda_j r_j=0$ 即 $\dot r_j=\lambda_j r_j$，解就是下一式的指数形式。）

每个方程的解就是一条指数曲线

$$r_j=r_{j0}\,\mathrm e^{\lambda_j t} \tag{2.4.49}$$

$r_{j0}$ 是第 $j$ 个模态坐标的初值，由初始条件确定。这一步与对称系统“每个模态单独按 $\cos\omega_j t$、$\sin\omega_j t$ 演化”完全对应，只是这里写成复指数的统一形式：$\lambda_j$ 的实部管衰减/增长，虚部管振荡。

**由初始条件定 $r_{j0}$。** 已知 $\boldsymbol q_0^{\mathrm T}=[\dot{\boldsymbol x}_0\ \ \boldsymbol x_0]$（初速度与初位移拼成的状态向量）。在 $t=0$ 处用 (2.4.47)：

$$\boldsymbol q_0=\boldsymbol\Psi\boldsymbol r_0 \tag{2.4.50}$$

两边前乘 $\boldsymbol\Xi^{\mathrm T}\tilde{\boldsymbol M}$，得 $\boldsymbol\Xi^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0=\boldsymbol\Xi^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\Psi\boldsymbol r_0=\tilde{\boldsymbol M}_{\mathrm p}\boldsymbol r_0$。

右边之所以只剩对角项，正是靠正交性 (2.4.43a)：非对角元全为零。于是逐个分量写出

$$r_{j0}=\frac{\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0}{\tilde M_{\mathrm p j}} \tag{2.4.51}$$

**读法**：分子的 $\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0$ 是把初始状态“投影”到第 $j$ 个模态上（用左向量去“量”右向量空间里的状态），分母是用模态质量做归一化。对称系统里这一步是 $\varphi_j^{\mathrm T}\boldsymbol M\boldsymbol x_0/m_j$ 的形式，结构完全相同，只是把 $\boldsymbol\varphi_j^{\mathrm T}$ 换成 $\boldsymbol\chi_j^{\mathrm T}$。

代回 (2.4.47)(2.4.49)，得到物理坐标下的自由振动

$$\boldsymbol q=\sum_{j=1}^{2n}\boldsymbol\psi_j r_j=\sum_{j=1}^{2n}\boldsymbol\psi_j\frac{\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0}{\tilde M_{\mathrm p j}}\,\mathrm e^{\lambda_j t} \tag{2.4.52}$$

这是本节的第一个主要结果。逐项拆开看：$\boldsymbol\psi_j$ 是第 $j$ 个复模态的**形状**；$\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0/\tilde M_{\mathrm p j}$ 是它被初始条件**激发出来的幅值**；$\mathrm e^{\lambda_j t}$ 是它的**时间历程**。三项相乘再对 $2n$ 个模态求和，就是完整响应。

**物理图像**：与对称系统的“各阶振型按各自固有频率自由地摆”相比，这里每一阶的“摆法”由右向量给出，而“这一阶能被什么样的初始状态激起”由左向量决定。由于两者不同，**某些初始状态可能几乎激不起某一阶**（当 $\boldsymbol\chi_j^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol q_0\approx0$ 时），这在对称系统里是不会出现的现象——那里 $r_{j0}=0$ 只对应于初始状态与 $\boldsymbol\varphi_j$ 严格 $\boldsymbol M$-正交。

## 简谐激励下的受迫响应

自由振动只回答“放开之后怎么动”。工程上更常问的是：**持续加一个正弦激励，稳态响应是什么样。** 这一小节给出闭式结果。

设激励为

$$\boldsymbol f=\boldsymbol F\,\mathrm e^{\mathrm i\omega t}$$

其中 $\omega$ 是激励角频率（$\mathrm{rad/s}$，实数），$\boldsymbol F$ 是激励的复幅值的向量（每个自由度一个分量；写成复指数只是为了后面求导方便，真实激励取其实部即可）。由于状态向量排列为 $[\dot{\boldsymbol x};\ \boldsymbol x]$，激励只出现在“位移那一半”方程里，所以要把激励写成 $\left[\begin{smallmatrix}\boldsymbol 0\\ \boldsymbol F\end{smallmatrix}\right]\mathrm e^{\mathrm i\omega t}$ 的形式。

**第一步：把激励换算成模态力。** 与坐标变换必须前乘 $\boldsymbol\Xi^{\mathrm T}$ 一致，定义复模态力向量

$$\boldsymbol P=\boldsymbol\Xi^{\mathrm T}\begin{bmatrix}\boldsymbol 0\\ \boldsymbol F\end{bmatrix}\mathrm e^{\mathrm i\omega t} \tag{2.4.53}$$

其分量写作 $P_j=\boldsymbol\chi_j^{\mathrm T}\boldsymbol F\,\mathrm e^{\mathrm i\omega t}$。这里出现了一个看起来“少了一截”的地方：$\boldsymbol\chi_j$ 是 $2n$ 维的，而 $\boldsymbol F$ 只有 $n$ 维。原因是 $\boldsymbol\chi_j^{\mathrm T}\left[\begin{smallmatrix}\boldsymbol 0\\ \boldsymbol F\end{smallmatrix}\right]$ 中与速度有关的那一半乘的是零，只留下 $\boldsymbol\chi_j$ 中对应位移的那一段与 $\boldsymbol F$ 的内积；原文把这一段直接简记为 $\boldsymbol\chi_j^{\mathrm T}\boldsymbol F$（式 (2.4.54)(2.4.55) 中进一步印成 $\boldsymbol\chi_j^{\mathrm T}\mathcal F$，含义相同）。

**第二步：解耦方程。** 把 (2.4.47) 代入含激励的完整方程并前乘 $\boldsymbol\Xi^{\mathrm T}$，得到的解耦受迫振动方程与对称系统的式 (2.4.23) 形式相同，即第 $j$ 个方程为

$$\tilde M_{\mathrm p j}\dot r_j+\tilde K_{\mathrm p j}r_j=P_j$$

**第三步：取稳态特解。** 设 $r_j=R_j\mathrm e^{\mathrm i\omega t}$，代入后 $\dot r_j=\mathrm i\omega R_j\mathrm e^{\mathrm i\omega t}$，消去公因子，并用 (2.4.45) 把 $\tilde K_{\mathrm p j}$ 换成 $-\lambda_j\tilde M_{\mathrm p j}$，就得到幅值系数

$$R_j=\frac{\boldsymbol\chi_j^{\mathrm T}\boldsymbol F}{\tilde M_{\mathrm p j}\,(\mathrm i\omega-\lambda_j)} \tag{2.4.54}$$

**第四步：回到物理坐标。** 用 (2.4.47) 叠加，得简谐激励下的稳态响应

$$\boldsymbol q=\sum_{j=1}^{2n}\boldsymbol\psi_j\frac{\boldsymbol\chi_j^{\mathrm T}\boldsymbol F}{\tilde M_{\mathrm p j}\left(\mathrm i\omega-\lambda_j\right)}\mathrm e^{\mathrm i\omega t} \tag{2.4.55}$$

这就是本节的第二个主要结果。逐项读法：

- $\boldsymbol\psi_j$：第 $j$ 个复模态在物理坐标里的形状（决定“各自由度按什么比例一起动”）；
- $\boldsymbol\chi_j^{\mathrm T}\boldsymbol F$：激励被第 $j$ 个模态“接收”了多少，即模态参与因子（用**左**向量去量激励，这与自由振动里用左向量去量初始状态完全一致）；
- $\tilde M_{\mathrm p j}$：模态质量的归一化因子；
- $\dfrac{1}{\mathrm i\omega-\lambda_j}$：模态放大器的频率响应，分母越小响应越大。

**共振在哪里发生？** 把本征值写成 $\lambda_j=-\sigma_j+\mathrm i\omega_{\mathrm d j}$（$\sigma_j>0$ 表示衰减率，$\omega_{\mathrm d j}$ 是有阻尼固有频率）代入分母：

$$\mathrm i\omega-\lambda_j=\sigma_j+\mathrm i(\omega-\omega_{\mathrm d j})$$

它的模是 $\sqrt{\sigma_j^2+(\omega-\omega_{\mathrm d j})^2}$，在 $\omega=\omega_{\mathrm d j}$ 时取最小值，响应幅值达到峰值 $\propto 1/\sigma_j$。由此可以读出两条重要事实：

1. **有阻尼时峰值是有限的**，分母最小值为 $\sigma_j$ 而不是零，所以“共振＝幅值无穷大”只在 $\sigma_j\to0$（无阻尼）的极限下成立；
2. **共振频率由 $\lambda_j$ 的虚部决定**，而不是由某个实数固有频率决定。若想改变响应的大小，最直接的参数就是 $\sigma_j$ 与 $\omega_{\mathrm d j}$，它们由 $\tilde K_{\mathrm p j}/\tilde M_{\mathrm p j}$ 决定（(2.4.45)）。

这也说明：非对称性并没有改变“共振”的机理（分母趋零），它改变的是两件事——**模态力用 $\boldsymbol\chi^{\mathrm T}$ 取、模态质量用 $\boldsymbol\chi^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi$ 算**。工程师常说的“这一阶容不容易被激起”，在非对称系统里就变成“$\boldsymbol\chi_j^{\mathrm T}\boldsymbol F$ 大不大”，这已不单是振型（右向量）的问题。

## 和对称系统到底差在哪、哪些结论可以直接使用

把本节与对称系统的分析流程逐环对照，可以看出“形式几乎一样，内容换了两处”：

| 环节 | 对称系统 | 非对称系统（本节） |
|---|---|---|
| 本征问题 | 一个方程 $\boldsymbol K\boldsymbol\varphi=\omega_0^2\boldsymbol M\boldsymbol\varphi$ | 右 (2.4.34) 与左 (2.4.37) 两个方程 |
| 解耦依据 | $\boldsymbol\varphi_i^{\mathrm T}\boldsymbol M\boldsymbol\varphi_j=0$ | $\boldsymbol\chi_i^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_j=0$（$\lambda_i\neq\lambda_j$） |
| 坐标变换 | 只用 $\boldsymbol\Phi$ | 展开用 $\boldsymbol\Psi$，投影用 $\boldsymbol\Xi^{\mathrm T}$ |
| 稳态响应 | $\sum_j\boldsymbol\varphi_j\dfrac{\boldsymbol\varphi_j^{\mathrm T}\boldsymbol F}{m_j(\omega_0^2-\omega^2+\mathrm i2\zeta\omega_0\omega)}$ | 式 (2.4.55) |

**能直接沿用的部分**：解耦的思路、叠加求和的结构、由初始条件定模态初值的做法、把简谐激励化为模态力的做法，甚至 (2.4.48a) 与对称系统解耦后方程的形式都相同。所以教材说“响应分析方法与对称系统类似”。

**不能直接沿用的部分**（这是最容易出错的地方）：

1. **不能只解一个本征问题**。少了左本征向量就既写不出正交关系，也做不了投影；
2. **不能用 $\boldsymbol\psi_i^{\mathrm T}\tilde{\boldsymbol M}\boldsymbol\psi_j=0$ 做正交性**。两个右向量之间一般不正交，用它去解耦会得到仍然耦合的方程组；
3. **实模态叠加不成立**。本节的模态是复模态，$\boldsymbol\psi_j$ 一般是复向量，各自由度之间存在相位差，振动形态不再是“同相或反相一起到达极值”的驻波。

## 结论成立的前提（务必逐条对照）

本节所有公式都是在这一组前提下得到的，超出范围就不能直接引用：

- **线性、定常系统**：$\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}$ 是常矩阵，方程对 $\boldsymbol q$ 线性。非线性或时变（如参激）系统不在本节范围内。
- **已化为状态空间形式**：$\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}$ 是 $2n\times2n$ 矩阵，已把 $\boldsymbol M$、$\boldsymbol C$、$\boldsymbol K$ 一起吸收（原文式 (2.4.1)~(2.4.4)）。因此**阻尼已包含在内**，而且不要求比例阻尼——这正是复模态理论的价值所在：即使 $\boldsymbol C$ 非比例、甚至 $\boldsymbol K$、$\boldsymbol C$、$\boldsymbol M$ 不对称，只要写成状态方程，本节方法照样成立。
- **本征值互异**：正交条件 (2.4.43) 明确标注了 $\lambda_i\neq\lambda_j$。若出现重本征值（尤其矩阵亏损、本征向量不够用时），需另行处理，本节没有给出，不能直接把 (2.4.43)、(2.4.46) 套上去。
- **只讨论了两类问题**：自由振动与简谐激励下的稳态响应。一般激励（瞬态响应）教材只说明“仿照对称系统有关方法”处理，没有给出显式表达式，此处也不代为补充；若要写，思路仍是用 (2.4.51) 的投影 + 卷积（杜哈梅）形式，但那属于原文未展开的内容。
- **响应是稳态响应**：(2.4.55) 是激励下的特解，不含由初始条件决定的自由振动部分。真实响应是二者之和（瞬态 + 稳态），瞬态项按 $\mathrm e^{\lambda_j t}$ 衰减，衰减快慢由 $\sigma_j$ 决定。

**关于稳定性，本节只给出了“怎么算”，没有给出“怎么判”。** 由 (2.4.45)，$\lambda_j=-\tilde K_{\mathrm p j}/\tilde M_{\mathrm p j}$，本征值完全由左右向量与矩阵决定；因此稳定性判断只能落到 $\lambda_j$ 的**实部符号**上——所有本征值实部为负则扰动衰减（渐近稳定），出现正实部则响应随时间指数增长（不稳定），实部为零则处于临界状态，此时线性分析无法定论。教材在本片段中并未展开临界状态的判别与陀螺系统稳定性的专门讨论，这里点到为止，不补充原文没有的结论。

## 四组容易混的概念

**（1）非对称 ≠ 非保守。** 非对称指的是矩阵属性（$\boldsymbol M$、$\boldsymbol K$、$\boldsymbol C$ 至少一个不对称）；非保守指的是力是否对系统做净功。二者相关但不等价：本节提到的科里奥利力来自反对称矩阵，它是陀螺力，不做功，但矩阵确实不对称。所以看到“矩阵不对称”不能推断“能量一定被耗散或输入”。

**（2）非对称 ≠ 不稳定。** 不对称只决定“要用两套本征向量”，不决定“响应会发散”。稳定性只由 $\lambda_j$ 的实部决定。一个非对称系统完全可能所有 $\lambda_j$ 实部为负而稳定。

**（3）非对称系统用复模态 ≠ 只有非对称系统才用复模态。** 对称系统在**非比例阻尼**下，实模态也无法解耦，同样要转入状态空间用复模态；但那时系统仍是自伴随的，**左右本征向量相同**（$\boldsymbol\chi_j$ 与 $\boldsymbol\psi_j$ 重合）。本节的区别在于“自伴随性丢失”，即必须同时保留两套向量。反之，“左右向量不同”才是非自伴随的标志。

**（4）对称与自伴随不是同义词。** 教材给出了一个方向的结论：对称系统一定是自伴随系统；反过来不一定。判断时仍要回到 $\tilde{\boldsymbol M}^{\mathrm T}\neq\tilde{\boldsymbol M}$ 或 $\tilde{\boldsymbol K}^{\mathrm T}\neq\tilde{\boldsymbol K}$ 上去看，而不能只看“非自伴随”这个结论。

## 一个最小例子：$2\times2$ 时左右本征向量为什么不一样

（下面这个矩阵只用来说明“左右”两个词的几何含义，不是教材例题，也不代表任何具体结构。）

取一个二阶非对称实矩阵 $\boldsymbol A=\begin{bmatrix}1&1\\0&2\end{bmatrix}$。

- 右本征向量满足 $\boldsymbol A\boldsymbol\psi=\lambda\boldsymbol\psi$：$\lambda_1=1$ 时 $\boldsymbol\psi_1=[1\ \ 0]^{\mathrm T}$，$\lambda_2=2$ 时 $\boldsymbol\psi_2=[1\ \ 1]^{\mathrm T}$；
- 左本征向量满足 $\boldsymbol A^{\mathrm T}\boldsymbol\chi=\lambda\boldsymbol\chi$：$\boldsymbol A^{\mathrm T}=\begin{bmatrix}1&0\\1&2\end{bmatrix}$，$\lambda_1=1$ 时 $\boldsymbol\chi_1=[1\ \ -1]^{\mathrm T}$，$\lambda_2=2$ 时 $\boldsymbol\chi_2=[0\ \ 1]^{\mathrm T}$。

可以看到：本征值只有 $\{1,2\}$ 一套（与 (2.4.35)=(2.4.38) 的结论一致），但 $\boldsymbol\psi_1\neq\boldsymbol\chi_1$、$\boldsymbol\psi_2\neq\boldsymbol\chi_2$。再验证双正交性：$\boldsymbol\chi_1^{\mathrm T}\boldsymbol\psi_2=[1\ -1]\cdot[1\ 1]^{\mathrm T}=0$——确实是“左乘右才为零”，若换成 $\boldsymbol\psi_1^{\mathrm T}\boldsymbol\psi_2=1\neq0$，正交性立刻失效。这就是 (2.4.43) 的来历，也是本节所有公式里“一个右、一个左”配对的根本原因。

## 这一段的逻辑主线

把全节串起来看，它其实是一句话的展开：**“对称性丢了，但线性代数的对角化并没有丢，只是要从‘一个基’变成‘两个基’。”**

1. **问题**：$\boldsymbol M$、$\boldsymbol K$、$\boldsymbol C$ 中至少一个不对称，原系统与转置系统不同（非自伴随），实振型正交性失效；
2. **工具**：写出伴随方程 (2.4.32)，得到右本征问题 (2.4.34) 与左本征问题 (2.4.37)；两者本征值相同、本征向量不同；
3. **关键性质**：交叉相乘再相减，得到双正交关系 (2.4.43)；
4. **对角化**：用 $\boldsymbol\Xi^{\mathrm T}$ 左夹、$\boldsymbol\Psi$ 右夹，把 $\tilde{\boldsymbol M}$、$\tilde{\boldsymbol K}$ 变成对角阵 (2.4.46)；
5. **自由振动**：$\boldsymbol q=\boldsymbol\Psi\boldsymbol r$，模态初值由左向量投影给出 (2.4.51)，响应为 (2.4.52)；
6. **受迫振动**：模态力同样用左向量取 (2.4.53)，稳态响应为 (2.4.55)，共振仍由分母 $\mathrm i\omega-\lambda_j$ 决定，有阻尼时幅值有限；
7. **边界**：以上全部要求线性定常、本征值互异、讨论的是自由振动与简谐激励稳态响应；稳定性讨论要另看 $\lambda_j$ 的实部，而原文在本片段中未展开。

## §2.5 与其“耗掉”振动，不如“抵消”振动

现代机械越来越高速，随之而来的振动、噪声和振动疲劳会限制设备性能、破坏运行稳定性并污染环境。原文先交代了一条主流减振思路——**阻尼技术**，即用耗能的方式把振动能量变成热。它按阻尼的来源分为以下几类：

| 类型 | 做法 | 原文举例 |
| --- | --- | --- |
| 系统阻尼 | 在系统中专门设置阻尼元件 | 减振弹簧、冲击阻尼器 |
| 结构阻尼 | 在部分结构上附加材料或附加结构 | 库仑摩擦阻尼、复合结构阻尼 |
| 材料阻尼 | 依靠材料本身的高阻尼特性 | 高阻尼合金等 |

本节介绍的却是**另一条完全不同的思路**：不靠耗能，而是在原系统上附加一个质量-弹簧系统，靠附加系统产生的力去**抵消激振力**，使原系统“动力平衡”而不再振动。由于它是通过力学平衡实现减振，原文把它称为**动力消振器**或减振器，工程上习惯叫**吸振器**。名字里的“吸”容易让人误以为它把能量吸走了，其实它的工作方式是“以力抗力”。

具体工程原型是**支承在弹性基础上的电机**：把电机简化为质量 $m_1$（kg）、弹簧刚度 $k_1$（N/m）的单自由度系统，不计阻尼。转子不平衡使电机在旋转时受到简谐激振力 $F_1\sin\omega t$，其中 $F_1$ 是激振力幅值（N），$\omega=2\pi n$ 是激振角频率（rad/s，$n$ 为转速）。这个系统称为**原系统**，其固有角频率为 $\sqrt{k_1/m_1}$。当 $\omega=\sqrt{k_1/m_1}$ 时原系统发生共振，振幅急剧放大。本节的任务就是：**设计一个附加的质量-弹簧系统（质量 $m_2$、刚度 $k_2$），把原系统的共振问题消掉。**

需要注意，这里处理的是**单自由度主系统 + 单频简谐激励 + 线性 + 无阻尼（主系统）** 的情形，后面所有公式都在这个前提下成立。

## 把两个系统拼成一个两自由度系统

附加系统装上以后，电机和附加质量通过弹簧 $k_2$ 相互连接，整个装置变成**两自由度系统**。于是问题就从“一个质量受迫振动”变成了“两个质量相互耦合的受迫振动”。

记 $x_1$、$x_2$ 分别是电机（主质量 $m_1$）和附加质量 $m_2$ 相对自身静平衡位置的**绝对位移**（m），$\dot x$、$\ddot x$ 为对应的速度和加速度。新系统的振动微分方程为

$$
\begin{bmatrix} m_1 & 0 \\ 0 & m_2 \end{bmatrix}
\begin{bmatrix} \ddot x_1 \\ \ddot x_2 \end{bmatrix}
+
\begin{bmatrix} k_1+k_2 & -k_2 \\ -k_2 & k_2 \end{bmatrix}
\begin{bmatrix} x_1 \\ x_2 \end{bmatrix}
=
\begin{bmatrix} F_1 \\ 0 \end{bmatrix}\sin\omega t
\tag{2.5.1}
$$

逐项读这个方程，就能看出建模的全部内容：

- **质量矩阵** $M=\mathrm{diag}(m_1,m_2)$ 是对角阵，因为两个质量各走各的绝对坐标，惯性力不耦合。
- **刚度矩阵** $K=\begin{bmatrix} k_1+k_2 & -k_2\\ -k_2 & k_2\end{bmatrix}$：主质量同时连着接地弹簧 $k_1$ 和连接弹簧 $k_2$，所以对角元是 $k_1+k_2$；附加质量只连着 $k_2$，对角元是 $k_2$；耦合项 $-k_2$ 来自弹簧 $k_2$ 的变形量是**相对位移** $x_2-x_1$，这一项就是两个质量“互相拽”的通道。
- **载荷向量** $[F_1,\ 0]^{\mathsf T}$：激振力只作用在主质量上，附加质量上没有任何外激励——这一点决定了反共振为什么可能。
- $K$ 是对称阵，所以这是**对称系统**；主系统无阻尼，阻尼矩阵此处为零。本节只求简谐激励下的**稳态响应**，不必借助模态叠加，直接解代数方程即可。

前提也要记住：线性弹簧、参数不随时间变化（定常系统）、单频简谐激励、两质量只沿同一方向平动。一旦弹簧进入非线性、或激励含多个频率成分，下面的结论就不能直接照搬。

## 反共振：为什么原系统可以“一点都不动”

无阻尼线性系统在简谐激励下的稳态响应仍是同频简谐振动，与激励同相或反相，因此只需确定幅值。设

$$
\begin{bmatrix} x_1 \\ x_2 \end{bmatrix}
=
\begin{bmatrix} X_1 \\ X_2 \end{bmatrix}\sin\omega t
\tag{2.5.2}
$$

其中 $X_1$、$X_2$ 分别是电机和附加质量的稳态振幅（m）。把式 (2.5.2) 代入式 (2.5.1)，$\sin\omega t$ 约掉，微分方程变成代数方程 $(K-\omega^2M)X=F$。用克莱姆法则求解，得

$$
\begin{bmatrix} X_1 \\ X_2 \end{bmatrix}
=
\frac{F_1}{\Delta(\omega)}
\begin{bmatrix} k_2-\omega^2 m_2 \\ k_2 \end{bmatrix}
\tag{2.5.3}
$$

其中分母是本征行列式

$$
\Delta(\omega)=\det(K-\omega^2 M)
=(k_1+k_2-\omega^2m_1)(k_2-\omega^2m_2)-k_2^2
\tag{2.5.4}
$$

“本征行列式”就是 $K-\omega^2M$ 的行列式，它的零点给出系统的固有频率：$\Delta(\omega)=0$ 称为**频率方程**，解出两个固有频率 $\omega_1$、$\omega_2$；当激振频率趋近 $\omega_1$ 或 $\omega_2$ 时，新系统共振，振幅趋于无穷。

关键在式 (2.5.3) 的**分子**。$X_1$ 的分子是 $F_1(k_2-\omega^2m_2)$，而 $k_2-\omega^2m_2$ 恰好就是附加质量-弹簧自身的“弹簧项与惯性项之差”。所以当

$$
\omega=\sqrt{k_2/m_2}
$$

时，$X_1=0$——**主质量静止不动，而附加质量仍在作简谐振动**。这种现象称为**反共振**，$\omega=\sqrt{k_2/m_2}$ 称为**反共振频率**，它恰好等于附加系统自身的固有频率（注意：不是新系统的两个固有频率之一）。

要让反共振点正好落在原系统的共振点上，即 $\omega=\sqrt{k_2/m_2}=\sqrt{k_1/m_1}$，只要附加系统的参数满足

$$
\frac{k_2}{m_2}=\frac{k_1}{m_1}
\tag{2.5.6}
$$

这就是**调谐条件**：吸振器自身的固有频率必须调到与主系统固有频率相同。满足该条件后，记

$$
\bar\omega=\frac{\omega}{\omega_0},\qquad
\omega_0=\sqrt{\frac{k_1}{m_1}},\qquad
\frac{k_2}{k_1}=\frac{m_2}{m_1}=\bar m
\tag{2.5.10}
$$

其中 $\bar\omega$ 是**频率比**（无量纲），$\omega_0$ 是**原系统的固有角频率**（rad/s），$\bar m$ 是**质量比**（无量纲）。式 (2.5.10) 的后一等号值得留意：调谐条件下刚度比与质量比相等，所以 $\bar m$ 既是质量比也是刚度比。

**为什么主质量能完全不动？** 在反共振点，$X_1=0$ 意味着 $\Delta(\omega)=-k_2^2$，于是 $X_2=F_1k_2/\Delta=-F_1/k_2$，即

$$
x_2=X_2\sin\omega t=-\frac{F_1}{k_2}\sin\omega t
\tag{2.5.7}
$$

附加质量与激振力**反相**。于是附加弹簧对主质量的弹性力

$$
k_2x_2=-F_1\sin\omega t
\tag{2.5.8}
$$

恰好与激振力大小相等、方向相反，两个力在式 (2.5.1) 第一行里互相抵消，主质量就没有净外力，自然不动。这就是本节开头的“动力平衡”四个字的全部含义：**用弹簧力去顶掉激振力**。

一个最简单的数值图像：若 $F_1=100\ \mathrm{N}$、$k_2=1\times10^5\ \mathrm{N/m}$，则附加质量的振幅 $|X_2|=F_1/k_2=1\ \mathrm{mm}$。可见 $k_2$ 取得越小，附加质量要走的行程越大；设计时必须校核弹簧的行程是否允许，这是无阻尼吸振器一个实际约束。相应地，若要求 $\omega_a=\sqrt{k_2/m_2}=100\ \mathrm{rad/s}$，则 $m_2=k_2/\omega_a^2=10\ \mathrm{kg}$，即附加质量的大小由“刚度”和“固有频率”两个要求共同确定。

**但“完全不动”只是稳态的理想结论。** 简谐激励下系统的总响应 = 稳态响应 + 伴随自由振动。无阻尼时伴随自由振动永不衰减，所以严格说原系统并不会静止，它的运动就是这个伴随自由振动；真实系统总有阻尼，伴随自由振动会逐渐衰减直至可忽略，因此**吸振器刚开始工作时，原系统作衰减振动，经过一段时间才近似不动**。这句话是无阻尼吸振器结论的适用前提之一。

## 无阻尼吸振器的代价：两个新共振峰，有效频带极窄

吸振器把 $\bar\omega=1$ 处的共振消掉了，但两自由度系统多出了一个固有频率，代价是新系统在别处多出共振。把式 (2.5.4) 置零（用调谐条件 $\delta=1$ 化简成无量纲形式）得频率方程

$$
\bar\omega^4-(2+\bar m)\bar\omega^2+1=0
\tag{2.5.9}
$$

解出

$$
\bar\omega_{1,2}=\sqrt{1+\frac{\bar m}{2}\mp\sqrt{\bar m\left(1+\frac{\bar m}{4}\right)}}
\tag{2.5.11}
$$

把 $\bar\omega=1$ 代入式 (2.5.9) 左端得 $-\bar m<0$，而 $\bar\omega\to0$ 与 $\bar\omega\to\infty$ 时左端都为正，所以**一个根在 $\bar\omega=1$ 之下、一个在其之上**，反共振点被两个共振点夹在中间。这正是图 2.5.3 中 $\xi=0$ 那条虚线有两个尖峰的原因。

两峰之间的距离就是无阻尼吸振器能起作用的频率范围：

$$
\bar\omega_2-\bar\omega_1=\sqrt{1+\frac{\bar m}{2}+\sqrt{\bar m\left(1+\frac{\bar m}{4}\right)}}-\sqrt{1+\frac{\bar m}{2}-\sqrt{\bar m\left(1+\frac{\bar m}{4}\right)}}
$$

代入数字看得更清楚：$\bar m=0.05$ 时 $\bar\omega_1\approx0.894$、$\bar\omega_2\approx1.118$，带宽约 $0.224$；$\bar m=0.01$ 时 $\bar\omega_1\approx0.951$、$\bar\omega_2\approx1.051$，带宽约 $0.100$。$\bar m\to0$（吸振器相对于主系统极轻）时带宽趋于零，两个共振峰向 $\bar\omega=1$ 无限靠拢。**物理图像**：吸振器太轻，只能在极窄的频带内“顶住”主质量；激励频率一旦偏离，主质量不仅失去保护，还会被新出现的共振峰放大。原文据此指出，无阻尼吸振器能起作用的频率范围很窄，要扩大频带就必须给吸振器加阻尼。

## 加黏性阻尼：方程、设解与幅频特性

在附加质量与主质量之间加一个黏性阻尼器，阻尼系数 $c_2$（N·s/m），此时只有**相对速度** $\dot x_2-\dot x_1$ 才产生阻尼力，系统运动方程为

$$
\begin{bmatrix} m_1 & 0 \\ 0 & m_2 \end{bmatrix}
\begin{bmatrix} \ddot x_1 \\ \ddot x_2 \end{bmatrix}
+
\begin{bmatrix} c_2 & -c_2 \\ -c_2 & c_2 \end{bmatrix}
\begin{bmatrix} \dot x_1 \\ \dot x_2 \end{bmatrix}
+
\begin{bmatrix} k_1+k_2 & -k_2 \\ -k_2 & k_2 \end{bmatrix}
\begin{bmatrix} x_1 \\ x_2 \end{bmatrix}
=
\begin{bmatrix} F_1 \\ 0 \end{bmatrix}\sin\omega t
\tag{2.5.12}
$$

阻尼矩阵的结构和刚度矩阵同型：对角元是 $c_2$，耦合项是 $-c_2$，因为阻尼力只取决于两个质量的相对速度；**没有接地阻尼，主系统本身仍按无阻尼处理**。

有阻尼后稳态响应与激振力之间有相位差，因此设

$$
x_1=A_1\cos(\omega t-\theta_1),\qquad
x_2=A_2\cos(\omega t-\theta_2)
\tag{2.5.13}
$$

其中 $A_1$、$A_2$ 是稳态振幅（m），$\theta_1$、$\theta_2$ 是相位差（rad），都由系统参数和激励参数决定。这里同样只取**稳态**特解，瞬态项因有阻尼而衰减，不在讨论范围内。设计吸振器的目的是控制原系统的振动，所以只关心 $A_1$。代入求解后得到振幅比

$$
\beta^2=\frac{(2\bar\omega\xi)^2+(\bar\omega^2-\delta^2)^2}
{(2\bar\omega\xi)^2(\bar\omega^2-1+\bar m\bar\omega^2)^2+
\big[\bar m(\bar\omega\delta)^2-(\bar\omega^2-\delta^2)(\bar\omega^2-1)\big]^2}
\tag{2.5.14}
$$

其中五个无量纲参数必须逐个弄清楚：

| 符号 | 定义 | 含义 |
| --- | --- | --- |
| $\beta$ | $A_1/(F_1/k_1)$ | 主质量振幅与其静位移之比（动力放大系数） |
| $\bar\omega$ | $\omega/\omega_0$ | 激振频率与原系统固有频率之比 |
| $\delta$ | $\omega_a/\omega_0$ | 吸振器固有频率 $\omega_a=\sqrt{k_2/m_2}$ 与原系统固有频率之比 |
| $\bar m$ | $m_2/m_1$ | 质量比 |
| $\xi$ | $c_2/(2m_2\omega_0)$ | 阻尼比 |

两点提醒。第一，$\delta$ 就是“调谐比”，$\delta=1$ 对应式 (2.5.6) 的调谐；它是有阻尼吸振器的一个**可设计量**，下面会看到最优值并不等于 1。第二，原文的 $\xi$ 用**主系统的 $\omega_0$** 归一，而不是用吸振器自己的 $\omega_a$ 归一，与单自由度里 $\zeta=c/(2\sqrt{mk})$ 的习惯写法不同，换算时容易出错，必须按本节的 $\xi=c_2/(2m_2\omega_0)$ 使用。

还需说明一处原文的印刷问题：式 (2.5.14) 分母方括号中原文多出一个系数“$6$”，而把它退化到 $\xi=0$ 时应得到式 (2.5.15)，两者只有在方括号为 $\bar m\bar\omega^2\delta^2-(\bar\omega^2-\delta^2)(\bar\omega^2-1)$ 时才一致。因此以式 (2.5.15) 的形式为准。

## 两条极限曲线与不动点 $S$、$T$

式 (2.5.14) 是全部讨论的出发点，先看两个极限。

**无阻尼极限 $\xi=0$**：式 (2.5.14) 退化为

$$
\beta^2=\frac{(\bar\omega^2-\delta^2)^2}
{\big[\bar m\bar\omega^2\delta^2-(\bar\omega^2-\delta^2)(\bar\omega^2-1)\big]^2}
\tag{2.5.15}
$$

分母为零处 $\beta\to\infty$，这就是无阻尼情形的两个共振峰，对应图 2.5.3 中标 $\xi=0$ 的虚线。

**阻尼无穷大极限 $\xi=\infty$**：阻尼大到两个质量黏结在一起，失去相对运动，整个系统退化为质量为 $m_1+m_2$、刚度为 $k_1$ 的**单自由度系统**，于是

$$
\beta^2=\frac{1}{(\bar\omega^2-1+\bar m\bar\omega^2)^2}
\tag{2.5.16}
$$

它只有一个共振峰，位置在 $\bar\omega=1/\sqrt{1+\bar m}$（把分母置零即得），即频率比被质量增加“压低”了，对应图 2.5.3 中标 $\xi=\infty$ 的虚线。

**关键观察**：无论 $\xi$ 取何值（$0<\xi<\infty$），$\beta-\bar\omega$ 曲线都通过同样的两个点 $S$ 和 $T$。理由是这两点的横坐标由“$\xi=0$ 曲线与 $\xi=\infty$ 曲线相交”决定，令式 (2.5.15) 与式 (2.5.16) 右端相等，得

$$
(2+\bar m)\bar\omega^4-2(1+\delta^2+\bar m\delta^2)\bar\omega^2+2\delta^2=0
\tag{2.5.17}
$$

解出 $S$、$T$ 的横坐标 $\bar\omega_1$、$\bar\omega_2$，再代回式 (2.5.16) 得纵坐标

$$
\beta_1=-\frac{1}{\bar\omega_1^2-1+\bar m\bar\omega_1^2},\qquad
\beta_2=\frac{1}{\bar\omega_2^2-1+\bar m\bar\omega_2^2}
\tag{2.5.18}
$$

$S$、$T$ 的意义是：**在这两个频率上阻尼“失效”**——不管阻尼比取多少，主质量振幅都一样。所以设计者能做的，只是调整曲线在 $S$、$T$ 之间的形状，把峰值压低。

## 最优调谐与最优阻尼

既然曲线必须过 $S$、$T$，让幅频曲线的最高点尽量低，就等价于**让 $S$、$T$ 恰好成为曲线的极值点且两者等高**（$\beta_1=\beta_2$）。这个思路把优化问题化成了代数条件。

**第一步，定调谐比 $\delta$。** 令 $\beta_1=\beta_2$，由式 (2.5.18) 可导出

$$
\bar\omega_1^2+\bar\omega_2^2=\frac{2}{1+\bar m}
\tag{2.5.19}
$$

另一方面，对式 (2.5.17) 用根与系数的关系（两根之和等于一次项系数比），得

$$
\bar\omega_1^2+\bar\omega_2^2=\frac{2(1+\delta^2+\bar m\delta^2)}{2+\bar m}
\tag{2.5.20}
$$

两式右端相等，解出

$$
\delta=\frac{1}{1+\bar m}
\tag{2.5.22}
$$

注意 $\delta_{\text{opt}}<1$：最优调谐要求吸振器的固有频率**略低于**主系统固有频率，而不是式 (2.5.6) 的严格相等。物理上可以这样理解：吸振器黏在主质量上，等于给主质量“加了一点质量”，主系统的等效固有频率被压低了，吸振器要跟着往下调。

**第二步，得峰值与横坐标。** 把式 (2.5.22) 代回式 (2.5.17)，解得 $S$、$T$ 的横坐标

$$
\bar\omega_{1,2}^2=\frac{1}{1+\bar m}\left(1\pm\sqrt{\frac{\bar m}{2+\bar m}}\right)
\tag{2.5.23}
$$

再代入式 (2.5.18) 得两者共同的峰值

$$
\beta_1=\beta_2=\sqrt{\frac{2+\bar m}{\bar m}}
\tag{2.5.24}
$$

由式 (2.5.23) 可见，有阻尼吸振器的工作频率范围远大于无阻尼情形（对照式 (2.5.11)），这正是加阻尼换来的收益。

**第三步，定阻尼比 $\xi$。** 把式 (2.5.22)、式 (2.5.23)、式 (2.5.24) 的 $\delta$、$\bar\omega$、$\beta$ 一起代入式 (2.5.14)，可解出 $\xi$ 与 $\bar m$ 的关系

$$
\xi^2=\frac{(\bar\omega^2-\delta^2)^2-\big[\bar m(\bar\omega\delta)^2-(\bar\omega^2-\delta^2)(\bar\omega^2-1)\big]^2\beta^2}
{(2\bar\omega)^2\big[(\bar\omega^2-1+\bar m\bar\omega^2)^2\beta^2-1\big]}
\tag{2.5.25}
$$

这里有一个技术细节：由于式 (2.5.17)、(2.5.18) 正是“让两条极限曲线相等”的条件，把最优值直接代入时，式 (2.5.25) 的分子和分母会同时出现为零的因子，形成 $0/0$，不能直接算出阻尼比。原文的处理办法是对 $\bar\omega_1$、$\bar\omega_2$ 施加一个极小的人为扰动（算例中取 $10^{-6}$），数值上绕开这个奇点后求出 $\xi$。

**设计步骤总结**：① 选定质量比 $\bar m$（通常受安装空间和质量限制，$\bar m$ 常取 0.05～0.25 量级）；② 由式 (2.5.22) 算 $\delta$；③ 由式 (2.5.23) 算 $\bar\omega_{1,2}$，由式 (2.5.24) 算峰值 $\beta$；④ 由式 (2.5.25) 算 $\xi$（配合微小扰动）。

原文给出的算例是 $\bar m=0.25$：$\delta=1/1.25=0.8$；$\bar\omega_{1,2}^2=0.8(1\mp 1/3)$，即 $\bar\omega_1\approx0.730$、$\bar\omega_2\approx1.033$；峰值 $\beta=\sqrt{2.25/0.25}=3$。**这个数字很有教育意义**：即使按最优设计，主质量的最大振幅仍是其静位移的 **3 倍**——吸振器把“无穷大”压成了“有限且可接受”，但不可能压到零。想进一步降低峰值只能加大 $\bar m$：$\bar m=0.05$ 时 $\beta=\sqrt{41}\approx6.4$，$\bar m=0.01$ 时 $\beta=\sqrt{201}\approx14.2$。所以**小吸振器省空间，代价是残余振动大**，这就是工程上必须在质量与效果之间取折中的定量依据。

![动力消振器的幅频曲线](images/ch2_absorber.png)

## 适用边界与几处容易混淆的地方

1. **激励频率必须比较稳定。** 原文明确指出，动力吸振器通常只适用于激励频率比较稳定的情况（如恒速运行的电机、内燃机某阶转速）。若激励频率变化幅度较大，固定参数的吸振器会失效，需要**可变参数的动力吸振器**，那是主动控制与被动控制的结合。这是本节最重要的适用范围限制。
2. **关于“完全消振”的三种程度。** 无阻尼吸振器只在 $\omega=\sqrt{k_2/m_2}$ 这一点上使 $X_1$ 严格为零；一旦偏离，不仅失去保护，还会遇到两个新共振峰。有阻尼吸振器在任何 $\xi$ 下 $X_1$ 都不为零（式 (2.5.14) 的分子含 $(2\bar\omega\xi)^2+(\bar\omega^2-\delta^2)^2>0$），最优设计也只是把峰值压到 $\sqrt{(2+\bar m)/\bar m}$ 倍静位移。**反共振是“零点”，共振是“极点”，两者不是一回事。**
3. **模型前提。** 主系统按单自由度、无阻尼、线性处理；阻尼只加在吸振器与主质量之间，且为黏性阻尼；激励为单频简谐、参数定常；只讨论稳态。若主系统本身有阻尼、或是多自由度/连续体系统、或阻尼为非比例阻尼，本节公式不再直接适用（原文未涉及这些情形）。文中开头介绍的库仑摩擦阻尼、材料阻尼只是减振手段的背景介绍，并未纳入式 (2.5.12)。
4. **消振器不等于隔振器。** 本节处理的是“在设备上就地加一个反向力把激振力顶掉”，作用于**设备本身**；隔振器则是切断振动向基础的传递路径，作用在**传递通道**上，两者的传递率概念和设计公式完全不同。隔振器不在本节范围内。
5. **瞬态必须交代。** 上述“原系统不动”都是稳态结论。无阻尼时原系统实际先作伴随自由振动、永不衰减；有阻尼时才逐渐衰减。工程上评估吸振器投入使用的过渡过程，不能只看稳态幅值。

## 符号一览

| 符号 | 含义 | 单位 | 说明 |
| --- | --- | --- | --- |
| $m_1,k_1$ | 主系统质量、刚度 | kg, N/m | 主系统无阻尼 |
| $m_2,k_2,c_2$ | 吸振器质量、刚度、阻尼系数 | kg, N/m, N·s/m | $c_2$ 仅在有阻尼时存在 |
| $x_1,x_2$ | 主质量、附加质量绝对位移 | m | 稳态 $x_i=A_i\cos(\omega t-\theta_i)$ |
| $F_1,\omega$ | 激振力幅值、激振角频率 | N, rad/s | 单频简谐，频率稳定 |
| $\omega_0,\omega_a$ | 主系统、吸振器固有角频率 | rad/s | $\omega_0=\sqrt{k_1/m_1}$，$\omega_a=\sqrt{k_2/m_2}$ |
| $\bar\omega,\delta,\bar m,\xi$ | 频率比、调谐比、质量比、阻尼比 | 无量纲 | $\delta_{\text{opt}}=1/(1+\bar m)$ |
| $\beta$ | $A_1/(F_1/k_1)$ | 无量纲 | 最优峰值 $\sqrt{(2+\bar m)/\bar m}$ |

**一句话收束**：动力吸振器的核心是“用一个附加质量-弹簧在反共振点产生与激振力反相的弹簧力”，无阻尼时它把 $\bar\omega=1$ 的共振换成两个靠得很近的新共振峰、有效频带极窄；加上黏性阻尼后，所有幅频曲线都通过两个不动点 $S$、$T$，按 $\delta=1/(1+\bar m)$ 调谐、按 $\xi$ 与 $\bar m$ 的关系选阻尼，可把峰值压到 $\sqrt{(2+\bar m)/\bar m}$ 倍静位移——代价是需要一定的附加质量，且整套结论只在单频、频率稳定的线性单自由度主系统上成立。
