
# GH 大规模化的严格理论：从 Gauss–Helmert 观测消元到 Schur 补与几何稀疏性

## 0. 写作范围与严格性说明

本文只做“纯理论闭环”讨论：所有基础公式要么直接引自可检索文献，要么明确标注为“由已引公式代数消元得到”的推论；不写任何未经出处支撑的“经验公式”。讨论目标不是重复 BA 教科书，而是回答一个更具体的问题：**Gauss–Helmert (GH) 模型怎样才能像大规模 BA 一样，严格地利用几何稀疏性完成大规模化？** 结论先行：GH 的大规模化不是单靠“换一个稀疏求解器”就能完成，而必须经过三层理论重写：  
(1) **先对 GH 的观测改正做精确消元**，把隐式 GH 变成带有精确约束协方差的显式加权残差问题；  
(2) **把所有“跨因子共享的被改正观测”提升为参数块并附加随机先验**，否则几何稀疏性会在观测侧被破坏；  
(3) **只有当每个因子被局部化为“小观测块 + 少量参数块”时，Schur 补、稀疏 Cholesky、PCG/SSOR、AMD/ND 排序等 BA 理论才会原封不动地适用。** 这一闭环分别由 GH 的标准线性化公式、GH/GM 等价理论、以及 BA 的 Schur 补理论共同支撑。[参考：R1, Eq. (5)–(11)；R2, Eq. (10)–(27)；R3, §6.1, Eq. (16)–(19)；R4, Eq. (4)–(12)]

## 1. 以 GH 为起点：线性化后真正需要求解的是什么

### 1.1 标准线性化形式

对非线性隐式约束
\[
g(l,x)=0
\]
在当前线性化点 \((l^a,x^a)\) 处，一阶展开后得到标准 GH 线性模型
\[
A\,\Delta x + B\,v + w = 0,
\]
其中 \(A=\partial g/\partial x\)，\(B=\partial g/\partial l\)，\(v\) 是观测改正，\(\Delta x\) 是参数增量，\(w=g(l^a,x^a)\) 是闭合差。若观测协方差为 \(\Sigma_{ll}\)，则 GH 在线性步内求解的是
\[
\min_{\Delta x,v}\ \frac12\, v^{T}\Sigma_{ll}^{-1}v
\quad\text{s.t.}\quad
A\Delta x + Bv + w = 0.
\]
这正是 GH 的核心：参数和观测都允许被改正，但代价只对观测改正二次加权；Soheilian–Brédif 在圆重建问题上、Schneider–Stachniss–Förstner 在隐式 trifocal/epipolar BA 上都采用了这一标准形式，只是符号转置习惯略有不同。[参考：R1, Eq. (5)–(10)；R2, Eq. (10)–(18)]

为书写方便，下文统一记
\[
c:=-w,
\]
于是模型写成
\[
A\Delta x + Bv = c.
\]
这只是符号替换，不改变任何理论内容。[参考：由 R1, Eq. (5)–(10) 与 R2, Eq. (14) 直接改写]

### 1.2 KKT 形式与精确观测消元

对

\[
\min_{\Delta x,v}\ \frac12\, v^{T}\Sigma_{ll}^{-1}v
\quad\text{s.t.}\quad
A\Delta x + Bv = c
\]

引入拉格朗日乘子 \(\lambda\)，拉格朗日函数为

\[
\mathcal L(\Delta x,v,\lambda)=
\frac12\,v^{T}\Sigma_{ll}^{-1}v+
\lambda^{T}(A\Delta x+Bv-c).
\]

对 \(\Delta x,v,\lambda\) 求驻点，得到 KKT 条件

\[
A^{T}\lambda=0,\qquad
\Sigma_{ll}^{-1}v + B^{T}\lambda = 0,\qquad
A\Delta x + Bv = c.
\]

第二式给出

\[
v = -\Sigma_{ll}B^{T}\lambda.
\]
将其代回约束，有
\[
A\Delta x - B\Sigma_{ll}B^{T}\lambda = c.
\]
若
\[
\Sigma_{gg}:=B\Sigma_{ll}B^{T}
\]
可逆，则
\[
\lambda = \Sigma_{gg}^{-1}(A\Delta x-c).
\]
再代入 \(A^{T}\lambda=0\)，得到精确的 GH 约化法方程
\[
A^{T}W A\,\Delta x = A^{T}W c,
\qquad
W:=\Sigma_{gg}^{-1}=(B\Sigma_{ll}B^{T})^{-1}.
\]
与此同时，最优观测改正由
\[
v = \Sigma_{ll}B^{T}W(c-A\Delta x)
\]
恢复。这个公式族不是近似式，而是 GH 线性步的精确消元结果；它与 Soheilian–Brédif 的
\[
N=A^{T}MA,\qquad M=(B\Sigma_{ll}B^{T})^{-1}
\]
完全同构，也与 Schneider 等在隐式 BA 中写下的
\[
A^{T}W_{gg}A\,\Delta x = A^{T}W_{gg}c_g
\]
是同一件事。[参考：R1, Eq. (8)–(10)；R2, Eq. (16)–(18)；下式由这些公式代数消元得到]

### 1.3 GH 与等价显式残差模型：第一层闭环

由上节最优 \(v\) 回代到目标函数，可得只关于参数增量的精确二次型

\[
\phi(\Delta x)=
\frac12(c-A\Delta x)^{T}W(c-A\Delta x).
\]

因此，GH 在线性步上**完全等价**于一个显式的加权最小二乘问题：残差是隐式约束的闭合差 \(c-A\Delta x\)，其权矩阵不是原始观测权，而是

\[
W=(B\Sigma_{ll}B^{T})^{-1}.
\]

换言之，GH 的“贵”不在于它不能写成最小二乘，而在于这个显式残差的协方差不是先验给定，而要由 \(B\Sigma_{ll}B^{T}\) 在当前线性化点重新计算。Schneider 等明确指出：把 \(v_g:=Bv\) 视为“约束残差”，即可得到等价的 Gauss–Markov 模型；但只有在**每次迭代都用拟合后的观测重算 \(A,B,\Sigma_{gg}\)** 时，这个 GM 视角才与 GH 严格一致。[参考：R2, Eq. (25)–(26) 及其后续讨论；R8 对 GH 与 GN 的“同构性”有更一般的解释]

**边界 1：** 上述精确约化要求 \(\Sigma_{gg}=B\Sigma_{ll}B^{T}\) 可逆。若其奇异，则标准逆公式失效，需要进入带奇异散布矩阵的广义 GHM；Hu–Fang 证明了在放松 Neitzel–Schaffrin 秩条件后，广义 GHM 仍可建立唯一的最优线性解，但此时必须改用广义逆/更一般的投影公式，而不能再机械使用 \((B\Sigma_{ll}B^{T})^{-1}\)。[参考：R7]

## 2. 大规模 GH 的第一条必要理论：共享被改正观测必须“提升”为参数块

### 2.1 为什么原始 GH 直接堆叠会破坏稀疏性

GH 最初常把“相机位姿有先验但可被改正”直接写在观测向量里。例如 Soheilian–Brédif 的单圆模型在每幅图像里都把
\[
L_i=(\mathrm{pose}_i,\ \mathrm{ellipse}_i)
\]
作为观测，GH 在求解时同时改正椭圆参数与相机位姿观测。[参考：R1, Eq. (29)–(30)]  
但一旦进入**多目标/多圆/多轨**的大规模场景，同一台相机的位姿会出现在许多因子里。如果仍把这同一个位姿看成“被改正观测”，那么由
\[
\Sigma_{gg}=B\Sigma_{ll}B^{T}
\]
立刻可知：任意两个共享同一观测块 \(s_j\) 的因子 \(g_i,g_k\) 会产生非零交叉协方差
\[
\Sigma_{g_i g_k}=B_{i,s_j}\,\Sigma_{s_j s_j}\,B_{k,s_j}^{T}.
\]
因此，约束权矩阵 \(W=\Sigma_{gg}^{-1}\) 会把这些因子在观测侧强耦合起来；局部因子之间不再独立，稀疏因子图被破坏。Schneider 等在多视图隐式约束 BA 中给出的
\[
\Sigma_{g_i g_i}=B_i^{T}\Sigma_{l_i l_i}B_i
\]
及其“共享观测导致 \(W_{g_i g_i}\) 一般为满矩阵”的讨论，正是这一现象的局部版。[参考：R2, Eq. (22)–(24) 及对应文字说明]

这一步给出大规模 GH 的首个硬结论：**凡是在多个因子之间共享、同时又允许改正的观测，不能继续留在“观测侧”里；否则 exact GH 的约束协方差会跨因子扩散，几何稀疏性在还没进入法方程之前就已经被破坏。** 这不是数值技巧，而是由 \(\Sigma_{gg}=B\Sigma_{ll}B^{T}\) 的代数结构直接推出的。[参考：由上式与 R2, Eq. (22)–(24) 直接推得]

### 2.2 精确重参数化：观测提升为带随机先验的参数

设 \(s_j\) 是一个被多个因子共享、原先作为“可被改正观测”的块；记其改正为 \(v_{s_j}\)，协方差为 \(\Sigma_{s_j s_j}\)。原始 GH 目标中对应代价为
\[
\frac12\,v_{s_j}^{T}\Sigma_{s_j s_j}^{-1}v_{s_j}.
\]
定义新的参数块
\[
y_j := s_j + v_{s_j}.
\]
由于 \(v_{s_j}=y_j-s_j\)，上式可**严格等价**改写为参数先验项
\[
\frac12\,(y_j-s_j)^{T}\Sigma_{s_j s_j}^{-1}(y_j-s_j).
\]
同时，所有原约束里对“\(s_j+v_{s_j}\)”的依赖，都等价替换为对参数 \(y_j\) 的依赖。这是一个双射变量变换，不是近似：原问题与新问题在目标值、可行集、最优解之间一一对应。[参考：由 R1/R2 的 GH 目标函数定义直接变量代换得到]

因此，GH 的大规模化必须先做如下**精确理论变换**：

\[
\text{共享观测 } s_j \text{ 及其改正 } v_{s_j}
\quad\Longleftrightarrow\quad
\text{参数块 } y_j \text{ + 高斯先验 } (y_j-s_j,\Sigma_{s_j s_j}).
\]

对 BA 类问题，这个 \(y_j\) 正是相机位姿、内参、时间偏移、IMU bias 等“共享几何状态”。完成这个提升之后，观测侧只保留每个因子自己的局部测量；全局共享量全部搬到参数侧，因而稀疏耦合转移成**参数图的局部邻接**，这正是 BA/g2o/Ceres/SBA 所依赖的结构。[参考：R3, §1 与 §6.1；R4, Eq. (5)–(8)；R5]

### 2.3 结论：GH 大规模化不是“保留原始观测组织 + 换稀疏求解器”

到此可以严格地说：  
**如果共享位姿、共享内参、共享系统参数仍被保留为“被改正观测”，那么 exact GH 通常不会自然生成 BA 那样的稀疏法方程；要得到 BA 级别的几何稀疏性，必须先把这些共享观测提升为参数块，并把原观测权转化为参数先验。**  
这一步在代数上是完全等价的，在统计上保持原始高斯模型不变，在实现上则把“观测共享”改写为“参数共享”，从而让几何稀疏性回到熟悉的因子图/块稀疏 Hessian 框架中。[参考：由本节变量代换与 R3, R4 的 BA 稀疏框架共同推出]

## 3. 大规模 GH 的第二条必要理论：先做局部观测消元，再做参数 Schur 消元

### 3.1 局部因子化后的 exact GH 目标

完成“共享观测提升”为参数后，设每个局部因子 \(i\) 只保留自己的局部观测块 \(l_i\)，并依赖参数子集 \(x_i\)。在当前线性化点上，其 GH 线性化写成

\[
J_i\,\Delta x_i + B_i\,v_i = c_i,
\]

其中 \(J_i=\partial g_i/\partial x_i\)，\(B_i=\partial g_i/\partial l_i\)。按第 1 节的精确消元，局部观测改正 \(v_i\) 可被完全去掉，留下每个因子的 exact 二次项

\[
\phi_i(\Delta x_i)=
\frac12(c_i-J_i\Delta x_i)^{T}W_i(c_i-J_i\Delta x_i),
\qquad
W_i=(B_i\Sigma_{l_i l_i}B_i^{T})^{-1}.
\]

把所有参数先验与局部因子相加，得到大规模 exact GH 的标准目标

\[
\Phi(\Delta x)=
\frac12\sum_{j\in\mathcal P}
(\Delta y_j-d_j)^{T}\Sigma_{y_j}^{-1}(\Delta y_j-d_j)+
\frac12\sum_{i\in\mathcal F}
(c_i-J_i\Delta x_i)^{T}W_i(c_i-J_i\Delta x_i),
\]

其中 \(d_j\) 是线性化后的先验失配项。这个目标已经不再含有任何观测改正变量，但与原 GH 线性步完全等价。[参考：第 1 节精确消元公式；R2, Eq. (17)–(18), (25)–(26)]

这就是 GH 大规模化的**第一层消元**：把“观测改正”从优化变量中完全拿掉。只有先完成这一步，后面的 BA 式块稀疏 Hessian、Schur 补、PCG 才有严格对象可操作。[参考：R1, Eq. (8)–(10)；R2, Eq. (17)–(18), (25)–(26)]

### 3.2 全局 Hessian 的块稀疏表达

由上式直接展开，可得法方程

\[
H\,\Delta x = b,
\]

其中

\[
H = H_{\text{prior}} + \sum_{i\in\mathcal F} J_i^{T}W_i J_i,
\qquad
b = b_{\text{prior}} + \sum_{i\in\mathcal F} J_i^{T}W_i c_i.
\]

这就是 GH exact 约化之后的全局 Hessian。其几何稀疏性来自 \(J_i\) 的局部支持：若参数块 \(x_a,x_b\) 从不同时出现在同一个因子里，则

\[
H_{ab}=0.
\]

更精确地说，若把 \(J_i\) 按参数块分成 \(J_{ia},J_{ib}\)，则

\[
H_{ab}=
\sum_{i:\ a,b\in\mathcal V_i} J_{ia}^{T}W_i J_{ib},
\]

其中 \(\mathcal V_i\) 是因子 \(i\) 所涉及的参数块集合。因此

\[
H_{ab}\neq 0
\quad\Longleftrightarrow\quad
\exists\, i \text{ 使 } a,b\in\mathcal V_i .
\]

这就是 GH 大规模化中的“几何稀疏性定理”：**非零模式完全由因子-参数邻接图决定，而不由求解器决定。** [参考：R2, Eq. (21)–(24)；该块级非零判别由这些求和式直接推出]

### 3.3 一个关键边界：\(W_i\) 可以局部稠密，但全局仍可稀疏

在 exact GH 中，局部因子权
\[
W_i=(B_i\Sigma_{l_i l_i}B_i^{T})^{-1}
\]
即使由稀疏 \(B_i\) 生成，也可能是小尺度满矩阵。Schneider 等明确指出：当同一组约束共享同一组局部观测时，\(\Sigma_{g_i g_i}\) 往往并非对角/块对角，其逆一般是满的。[参考：R2, Eq. (22)–(24)]  
这并不与“大规模稀疏”矛盾：大规模稀疏性要求的是**全局 Hessian 在参数块图上稀疏**，而不是每个局部因子内部也稀疏。理论上必须接受“局部小稠密 + 全局大稀疏”的两层结构；这正是 GH exact 化后的正常形态。[参考：R2, Eq. (21)–(24)]

更进一步，Schneider 等给出一个对 exact GH 很关键但常被忽略的实现公式：与其显式求 \(W_i=\Sigma_{g_i g_i}^{-1}\)，不如只求所需乘积
\[
F_i := W_i A_i
\]
并通过求解局部线性系统
\[
\Sigma_{g_i g_i} F_i = A_i
\]
获得 \(F_i\)。这在 \(\Sigma_{g_i g_i}\) 局部稀疏但逆矩阵稠密时尤其重要，因为它避免了显式求逆且保持了精确 GH 的统计意义。[参考：R2, Eq. (24) 之后的说明]

## 4. 何时能获得与 BA 完全同型的块稀疏结构

### 4.1 BA 型因子的充要结构条件

Agarwal 等指出：经典 BA 的 Schur 高效性建立在一个非常具体的结构假设之上——每个残差项 \(f_i(x)\) 只依赖**一个相机块**和**一个点块**，即不存在“一个项同时含两个或更多相机块/点块”的情况。[参考：R4, Eq. (5) 前的结构假设]  
把这一点翻译到 exact GH 约化后的框架里，得到严格的 BA 型条件：

> 若每个 exact GH 因子 \(\phi_{ij}\) 只依赖一个全局块 \(y_j\) 和一个局部块 \(z_i\)，则全局 Hessian 可写成 BA 同型的
> \[
> H=
> \begin{bmatrix}
> U & E\\
> E^{T} & C
> \end{bmatrix},
> \]
> 其中 \(U\) 对全局块是块对角，\(C\) 对局部块是块对角，而 \(E\) 仅在存在观测关系 \((i,j)\) 处非零。

这里故意把 BA 文献中相机对角块 \(B\) 改记为 \(U\)，以免与 GH 的观测 Jacobian \(B_i\) 混淆。[参考：R4, Eq. (5)–(8)]

### 4.2 BA 同型块矩阵的精确表达

在上述条件下，对每个关系 \((i,j)\in\mathcal O\) 有局部因子

\[
\phi_{ij}=
\frac12(c_{ij}-J_{ij}^{y}\Delta y_j - J_{ij}^{z}\Delta z_i)^{T}
W_{ij}
(c_{ij}-J_{ij}^{y}\Delta y_j - J_{ij}^{z}\Delta z_i),
\]

于是三类块精确写成

\[
U_j=
H^{\text{prior}}_j+
\sum_{i:\,(i,j)\in\mathcal O}
(J_{ij}^{y})^{T}W_{ij}J_{ij}^{y},
\]

\[
C_i=
\sum_{j:\,(i,j)\in\mathcal O}
(J_{ij}^{z})^{T}W_{ij}J_{ij}^{z},
\]

\[
E_{ji}=
(J_{ij}^{y})^{T}W_{ij}J_{ij}^{z}.
\]

因此

\[
U=\operatorname{blkdiag}(U_1,\ldots,U_p),\qquad
C=\operatorname{blkdiag}(C_1,\ldots,C_q),
\]

而 \(E\) 的非零块模式与观测关系图 \(\mathcal O\) 完全一致。这个式子正是 BA Hessian 的 GH 化版本：唯一差别是权从“原始图像误差协方差”换成了 exact GH 的 \(W_{ij}=(B_{ij}\Sigma_{l_{ij}l_{ij}}B_{ij}^{T})^{-1}\)。[参考：R4, Eq. (5)–(8)；本式由第 3 节的 exact GH 因子求和直接得到]

### 4.3 结构边界：若单因子同时含多个全局块，\(U\) 不再块对角

若某个 exact GH 因子本身就是多视图隐式约束，例如 trifocal / epipolar-without-structure 这类因子，它会同时含多个相机块。此时虽然
\[
H=\sum_i J_i^{T}W_iJ_i
\]
仍然成立，但上式中的“全局块部分”不再是块对角，只能说是**因子图稀疏**而不是“经典 BA 型二部图稀疏”。Schneider 等在隐式 BA 中正是因此指出：GH 虽然统计上最优，但复杂度高于经典 BA；其原因并不是求解器太慢，而是因子本身的 arity 更高，导致 \(W_i\) 和 Hessian 耦合更复杂。[参考：R2, 引言及 Eq. (22)–(24)；R4, Eq. (5) 前的结构假设]

所以，若想把 GH 做到与 Ceres/SBA 同一等级的 Schur 效率，必须满足一个清晰的理论条件：  
**exact GH 约化后，因子应尽可能局部化为“一小块局部观测 + 一个全局参数块 + 一个局部参数块”。**  
这不是经验建议，而是 BA 型块对角结构的直接充要来源。[参考：R4, Eq. (5)–(8)；由本节推导]

## 5. Schur 补：GH 大规模化的第二层消元

### 5.1 精确 Schur 补公式

在 BA 同型块结构

\[
H=
\begin{bmatrix}
U & E\\
E^{T} & C
\end{bmatrix},
\qquad
\begin{bmatrix}
\Delta y\\
\Delta z
\end{bmatrix}=
\begin{bmatrix}
b_y\\
b_z
\end{bmatrix}
\]

下，只要 \(C\) 可逆，就可以对局部块 \(\Delta z\) 做 Schur 消元：

\[
\Delta z = C^{-1}(b_z - E^{T}\Delta y),
\]

代回得到 reduced system

\[
S\,\Delta y = r,
\qquad
S:=U-EC^{-1}E^{T},
\qquad
r:=b_y-EC^{-1}b_z.
\]

这是 Triggs 关于 Schur 补的一般块矩阵公式在 BA/GH 场景下的直接应用，也是 Agarwal 在大规模 BA 中用到的 reduced camera system。[参考：R3, Eq. (16)–(19)；R4, Eq. (6)–(8)]

在 BA/GH 的典型“多相机-多局部几何块”场景中，\(C\) 是块对角且块尺寸小，因此
\[
C^{-1}=\operatorname{blkdiag}(C_1^{-1},\ldots,C_q^{-1})
\]
可由逐块求逆高效得到；Agarwal 明确指出这一步在 BA 中是“极其便宜”的。Exact GH 若满足第 4 节的 BA 型局部化条件，同样享有这一性质。[参考：R4, Eq. (6)–(8) 及其文字说明]

### 5.2 reduced system 的几何稀疏性判别

Schur 补之后，相机-相机（更一般地，全局块-全局块）之间的非零模式满足
\[
S_{ab}\neq 0
\quad\Longleftrightarrow\quad
\exists\, i \text{ 使得 } z_i \text{ 同时与 } y_a,y_b \text{ 相连}.
\]
在经典 BA 里，这句话等价于“两个相机块共享至少一个点轨”；Agarwal 直接写出 reduced camera matrix 的块 \(S_{ij}\) 只有在两幅图像观测到共同点时才非零。[参考：R4, Eq. (8) 后的文字]  
对 GH 的 exact BA 型重写，结论完全一样：两台相机之间是否在 \(S\) 中相连，只取决于它们是否共同参与了某个局部几何块（一个圆、一个点、一个平面片、一个 ring target、一个多边形片段等）的约化因子。[参考：由 R4 的非零判别与第 4 节的 BA 型条件直接推出]

### 5.3 协方差恢复公式

若问题已通过 datum/gauge 约束变成非奇异，则块逆公式给出

\[
H^{-1}=
\begin{bmatrix}
S^{-1} & -S^{-1}EC^{-1}\\
-C^{-1}E^{T}S^{-1} & C^{-1}+C^{-1}E^{T}S^{-1}EC^{-1}
\end{bmatrix}.
\]

这说明：只要拿到 \(S^{-1}\) 或其所需块，便可恢复全局块与局部块的后验协方差；并不需要显式求整个 \(H^{-1}\)。这一点来自 Triggs 给出的通用 Schur 块逆公式，不依赖 BA 还是 GH。[参考：R3, Eq. (17) 及相关说明]

**边界 2：** 若未固定 gauge，\(H\) 与 \(S\) 一般奇异，上式不能直接用普通逆。此时必须先施加 datum/gauge 约束，或改用伪逆/商空间协方差，见第 7 节。[参考：R3, §9.2]

## 6. LM、稀疏直接法、PCG 与隐式 Schur 乘法：求解层的严格对象是什么

### 6.1 LM 只是把 exact GH Hessian 做了正则化

Agarwal 在大规模 BA 中从
\[
H_{\mu}(x)=J(x)^{T}J(x)+\mu D(x)^{T}D(x)
\]
出发，指出当 \(\mu D(x)\succ 0\) 时，\(H_{\mu}\) 是对称正定的，LM 步可由
\[
H_{\mu}(x)\,\Delta x = -g(x)
\]
求得。[参考：R4, Eq. (4)]  
对 exact GH 约化后的目标
\[
\Phi(\Delta x)=\frac12\sum_i \|c_i-J_i\Delta x_i\|_{W_i}^{2}+\text{prior}
\]
而言，只需把 whitened Jacobian 记为 \(\widetilde J_i=W_i^{1/2}J_i\)，则其 Gauss–Newton Hessian 就是
\[
H=\sum_i J_i^{T}W_iJ_i + H_{\text{prior}}.
\]
因此 GH 的 LM 正则化对象严格地就是
\[
H_{\mu}=H+\mu D^{T}D.
\]
换言之，**在完成 exact GH 观测消元之后，LM/GN/Trust-Region 的二阶求解理论与 BA 完全同构；区别只体现在 \(W_i\) 的构造，而不体现在 Schur/PCG/Cholesky 本身。** [参考：R4, Eq. (4)；该 GH 形式由第 3 节 exact 目标直接推出]

### 6.2 dense Schur 的边界与 sparse direct 的必要性

Agarwal 明确指出：若把 reduced system \(S\) 当成稠密矩阵存储与分解，则其空间复杂度为
\[
O(p^{2}),
\]
时间复杂度为
\[
O(p^{3}),
\]
这只适合“几百台相机以内”的小问题；但 \(S\) 在大多数 BA 里实际上相当稀疏，因为每幅图像只看见场景的一小部分。[参考：R4, Eq. (8) 后的复杂度讨论]  
对 GH exact BA 型系统，同样的结论一字不差成立：只有当第 4 节的 BA 型结构成立时，reduced system 才是应被重点利用的对象；一旦因子足够局部，\(S\) 的非零模式完全由“共同观测的局部块”决定，稀疏直接法才有意义。[参考：R4, Eq. (8) 后的文字；R3, §6.1]

进一步，Agarwal 指出稀疏直接法之所以能扩展，是因为它对 \(S\) 做稀疏存储，并通过重排序来尽量保持 Cholesky 因子稀疏；Triggs 也把 minimum degree、reverse Cuthill–McKee、nested dissection 等列为控制 fill-in 的典型策略。[参考：R4, Eq. (8) 后的文字；R3, Glossary 中关于 variable ordering 的条目]  
因此，**重排序不是实现细节，而是大规模 GH 的第三条必要理论：不对 \(S\) 做 fill-reducing ordering，Schur 结构即使理论上存在，也可能在数值分解阶段被填充成近稠密。** [参考：R3；R6]

### 6.3 截断 Newton / PCG 的严格停止准则

当 \(S\) 大到连构造本身都昂贵时，Agarwal 采用截断 Newton / inexact LM，并给出典型停止准则
\[
\|H_{\mu}(x)\Delta x + g(x)\| \le \eta_k \|g(x)\|,
\qquad 0<\eta_k<1.
\]
这说明迭代法并不是“拍脑袋近似”，而是有明确的 forcing sequence 理论；只要 \(\eta_k\le \eta_0<1\)，相应的截断 LM 收敛性仍可建立。[参考：R4, Eq. (9) 及相邻文字说明]  
对 exact GH 约化后的 Hessian 也是同一结论：只要线性子问题用的是 **exact GH Hessian \(H\)** 或其 LM 正则化 \(H_{\mu}\)，PCG 作用的对象就是严格的二阶线性化系统，而不是某种“弱化版 GH”。[参考：R4, Eq. (9)；第 3 节与本节推导]

### 6.4 预条件：为什么 Schur 补不只是一个“消元技巧”

Agarwal 给出块 Jacobi 预条件子
\[
M_J=
\begin{bmatrix}
U & 0\\
0 & C
\end{bmatrix},
\]
并指出对于块结构矩阵，这是 \(H_{\mu}\) 的最优块对角预条件子。[参考：R4, Eq. (10)]  
更重要的是 generalized SSOR 预条件子
\[
M_{\omega}(P)=
\begin{bmatrix}
P & \omega E\\
0 & C
\end{bmatrix}
\begin{bmatrix}
P^{-1} & 0\\
0 & C^{-1}
\end{bmatrix}
\begin{bmatrix}
P & 0\\
\omega E^{T} & C
\end{bmatrix},
\qquad 0\le \omega<2.
\]
当 \(\omega=1\) 时，对 \(H_{\mu}\) 使用 \(M_1(P)\) 做预条件，**严格等价**于对 reduced system \(S\) 使用 \(P\) 做预条件。[参考：R4, Eq. (11) 及其后续等价性说明]  
这意味着 Schur 补在大规模 GH 中有两种完全严格的角色：  
(1) 作为精确消元，得到 reduced system；  
(2) 作为预条件思想，构造更有效的 PCG。  
所以 Schur 补不是“只能用于直接法”的旧技巧，而是 exact GH 大规模求解的统一组织原则。[参考：R4, Eq. (11) 后的文字]

### 6.5 不显式构造 \(S\) 的矩阵-向量乘法

Agarwal 进一步给出一种避免显式构造 \(S\) 的精确乘法：
\[
x_1 = E^{T}x,\qquad
x_2 = C^{-1}x_1,\qquad
x_3 = E x_2,\qquad
x_4 = Ux,\qquad
Sx = x_4 - x_3.
\]
这是 reduced system 的 exact matvec，不包含任何统计近似；它只利用了 \(C\) 的块对角可逆性和 \(E\) 的稀疏乘法。[参考：R4, Eq. (12)]  
因此，在 exact GH 完成第 1 层观测消元、第 2 层参数分块之后，**ITERATIVE_SCHUR 一类思想**在理论上是完全成立的：即便不显式形成 \(S\)，也能对其执行精确 PCG。[参考：R4, Eq. (12) 与相关讨论]

## 7. Gauge / datum：GH 大规模化中必须显式处理的秩亏边界

### 7.1 为什么 Hessian 会奇异

Triggs 等指出，在视觉重建/BA 中，cost 对 gauge 轨道保持不变；若 \(G\) 的列张成局部 gauge 方向，则梯度与 Hessian 满足
\[
g^{T}G=0,\qquad HG=0.
\]
因此 Hessian 至少有 \(n_g\) 维零空间，这就是 gauge deficiency。[参考：R3, §9.2]  
对 exact GH 约化后的 Hessian，同样如此：GH 的统计模型并不会自动消除视觉几何中的相似变换/投影变换自由度；它只是在给定 gauge 下提供最优估计。因此，一旦问题本身只在相似/仿射/投影意义下可定，\(H\) 与 \(S\) 都将是奇异的。[参考：R3, §9.2；R4 关于 BA 变量块的讨论]

### 7.2 Gauge 约束与协方差的意义

Triggs 明确强调：协方差必须基于“on-gauge perturbations”；若允许沿 gauge 轨道的扰动，则这些方向不改变代价，协方差会发散。因此  
\[
\text{协方差不是绝对对象，而是相对于所选 gauge / datum 的对象。}
\]
也正因为如此，Triggs 明确写道 covariance matrices are gauge-dependent。[参考：R3, §9.1–§9.2 中关于 gauge/covariance 的讨论]  
于是，大规模 GH 中所有
\[
H^{-1},\quad S^{-1},\quad
\operatorname{Cov}(\hat x)
\]
之类公式都应附带一个前提：**问题已经通过外部控制、最小约束、自由网 S-transform、或伪逆-商空间处理，选定了 datum。** 否则逆并不存在，协方差也没有单一数值意义。[参考：R3, §9.1–§9.2]

### 7.3 结论：大规模 GH 的“数值线性代数层”必须知道 gauge

这一步的结论非常具体：  
**大规模 GH 不是“先稀疏求解，最后再想 datum”；datum/gauge 必须在 Schur、Cholesky、PCG、covariance recovery 的理论层一开始就被显式引入。**  
否则 reduced system 可能因零空间而无法稳定分解，或者得到的协方差根本没有几何意义。[参考：R3, §9.2；R4 关于大规模 BA Hessian 的讨论]

## 8. exact GH 与近似 GH 的边界：哪些简化一旦采用，就不再是严格 GH

### 8.1 exact GH 与等价 GM 的严格条件

Schneider 等明确写道：把隐式 GH 写成等价的 Gauss–Markov 模型是可行的，但要保持与 GH **严格一致**，每一次迭代都必须  
(1) 按 GH 求得观测改正 \(\Delta c_l\)，从而得到拟合观测 \(\hat l\)；  
(2) 在这些拟合观测和当前参数估计处重算 Jacobian \(A,B\)；  
(3) 使用 full constraint covariance
\[
\Sigma_{gg}=B\Sigma_{ll}B^{T}
\]
而不是其对角近似。[参考：R2, Eq. (18), (25)–(26) 与相邻解释]  
因此，若一个实现声称“我用 Ceres/GN 做的是 exact GH”，它必须满足上面三条；否则顶多是在解一个以 GH 为出发点的近似模型。[参考：R2]

### 8.2 近似 A：在线性化点上忽略拟合观测

Schneider 等把“在原始观测 \(l\) 处而非拟合观测 \(\hat l\) 处线性化 \(A,B\)”记为 CASE A，并指出噪声越大、离群越强，这个近似越差。[参考：R2, CASE A 讨论]  
用公式写，就是把 exact GH 需要的
\[
A(\hat l,\hat x),\quad B(\hat l,\hat x)
\]
近似成
\[
A(l,x^a),\quad B(l,x^a).
\]
这一步会改变 \(\Sigma_{gg}=B\Sigma_{ll}B^{T}\) 以及 Hessian \(A^{T}WA\)，因此不再是 exact GH。[参考：R2, CASE A]

### 8.3 近似 B：忽略约束之间的相关性

Schneider 等给出一个很典型的近似权：

\[
\Sigma_{gg}^{\text{CASE B}}=
\operatorname{Diag}\!\big(b_g^{T}\Sigma_{ll}b_g\big),
\]

即只保留每条约束自己的方差，忽略不同约束之间由共享观测引起的协方差。[参考：R2, Eq. (27)]  
这一步在计算上很诱人，因为它把原本可能小而稠密的 \(W_i=\Sigma_{gg}^{-1}\) 直接简化为对角或块对角；但从统计上说，它已经不再对应原始 GH 极大似然问题，只能算 suboptimal approximation。[参考：R2, CASE B/C 讨论]

### 8.4 近似 D：冻结第一轮权矩阵

另一个常见近似是只在第一轮迭代计算
\[
W_i^{(1)}=(B_i^{(1)}\Sigma_i B_i^{(1)T})^{-1},
\]
后续各轮直接复用，不再随线性化点更新。Schneider 等把它列为 CASE D，并明确指出：这也是近似，其误差主要取决于参数初值与最终估计之间的偏差。[参考：R2, CASE D 讨论]  
因此，“固定 GH 权矩阵再用标准 BA 求解器反复迭代”在理论上不是 exact GH，而是“first-iteration metric freezing”的近似模型。[参考：R2, CASE D]

### 8.5 一个必须正视的结论

对 large-scale GH 来说，下面两句话必须严格区分：  
- **exact GH large-scale**：每轮重算 \(A,B,\Sigma_{gg}\)，保留 full local correlation，且共享观测已提升为参数先验；  
- **GH-inspired approximate large-scale**：对 \(\Sigma_{gg}\) 对角化、冻结、或在原始观测处线性化，以便落入更廉价的 GM/pose-graph/standard-BA 框架。  
两者都可以有工程价值，但理论上不是一回事，统计最优性也不同。[参考：R2, §5.1–§5.2]

## 9. 回到 GH(2014) 圆/椭圆实现：为什么这个模型最适合做大规模 GH 的 BA 型重写

### 9.1 单圆 GH 因子本身就是“一相机 + 一几何块”的局部因子

Soheilian–Brédif 的 3D 圆投影写为

\[
E^{*}=
M\Big((C-S)(C-S)^{T}+[N]_{\times}^{2}\Big)M^{T},
\]

并用

\[
F(E^{*},E^{*}_{\text{obs}})=
\operatorname{vec5}(E^{*})-E_{33}^{*}\operatorname{vec5}(E_{\text{obs}}^{*})=0
\]

表达每幅图像上的 5 维隐式观测方程。[参考：R1, Eq. (26)–(30)]  
注意这个因子的参数依赖非常局部：它只含 **一个相机块** \((M_j,S_j)\) 和 **一个圆块** \((C_i,N_i)\)。因此，只要把“可被改正的相机位姿观测”提升为参数先验，第 4 节的 BA 型结构条件就自动成立；这意味着 GH 圆重建是极少数天然满足 BA 同型 Schur 条件的隐式 GH 模型之一。[参考：R1, Eq. (26)–(30)；第 4 节判别]

### 9.2 Jacobian 与局部权的 exact 形式

Soheilian–Brédif 还给出该因子的关键导数，例如

\[
\frac{\partial F}{\partial \operatorname{vec5}(E_{\text{obs}}^{*})}=
-E_{33}^{*}I_{5},
\]

\[
\frac{\partial E^{*}_{ij}}{\partial C}=
(C-S)^{T}A_{ij},
\qquad
\frac{\partial E^{*}_{ij}}{\partial N}=
N^{T}\Big(A_{ij}-(2M_i^{T}M_j)I_3\Big),
\]

其中

\[
A_{ij}=M_iM_j^{T}+M_jM_i^{T}.
\]

这些式子说明：每个圆-像对因子都能明确给出 \(J_{ij}^{y},J_{ij}^{z},B_{ij}\)；于是其 exact GH 局部权就是

\[
W_{ij}=\big(B_{ij}\Sigma_{l_{ij}l_{ij}}B_{ij}^{T}\big)^{-1}.
\]

所以 GH 圆重建并不缺少大规模化所需的解析对象；相反，它已经把 large-scale 所需的最关键 ingredients——局部 Jacobian、局部观测协方差传播、隐式残差——都给齐了。[参考：R1, Eq. (31)–(35)；第 1 节与第 3 节]

### 9.3 对多圆/多环目标的直接推广

一旦场景中有许多圆或同心环靶标，把每个 target 记为一个局部几何块 \(z_i\)，每幅图像上的每条边界记为一个局部观测因子 \(l_{ij}\)，则 exact GH 目标严格地写成

\[
\Phi(\Delta y,\Delta z)=
\frac12\sum_{j}
(\Delta y_j-d_j)^{T}\Sigma_{y_j}^{-1}(\Delta y_j-d_j)+
\frac12\sum_{(i,j)\in\mathcal O}
(c_{ij}-J_{ij}^{y}\Delta y_j-J_{ij}^{z}\Delta z_i)^{T}
W_{ij}
(c_{ij}-J_{ij}^{y}\Delta y_j-J_{ij}^{z}\Delta z_i),
\]

\[
W_{ij}=(B_{ij}\Sigma_{l_{ij}l_{ij}}B_{ij}^{T})^{-1}.
\]

若是同心双圆/圆环靶标，一个 image–target 对只不过从“1 个椭圆因子”变成“2 个椭圆因子”或“1 个更大的联合因子”；只要联合观测协方差

\[
\Sigma_{l_{ij}l_{ij}}=
\begin{bmatrix}
\Sigma_{\text{out}} & \Sigma_{\text{out,in}}\\
\Sigma_{\text{in,out}} & \Sigma_{\text{in}}
\end{bmatrix}
\]

被正确保留，上式仍是 exact GH。若直接丢掉 \(\Sigma_{\text{out,in}}\)，则落入第 8 节的相关性忽略近似，而不再是严格 GH。[参考：第 1 节 exact GH 约化；R1, Eq. (31)–(35)；R2, Eq. (27)]

### 9.4 这对你的 GH 实现意味着什么

对 Soheilian–Brédif 风格的 GH 圆/环实现，严格的大规模化路线不是“把原代码里的 pose observation 继续当 observation，然后用 SuiteSparse 去硬解大矩阵”；而是  
\[
\text{(原始 GH 的共享 pose observation)}
\ \Longrightarrow\
\text{(相机参数块 + 随机先验)}
\ \Longrightarrow\
\text{(每个圆/环-像对的 exact GH 因子)}
\ \Longrightarrow\
\text{BA 同型 Schur 系统}.
\]
这是由前述 exact 变量代换 + exact 观测消元 + BA 块结构条件共同决定的。只要采用这条理论链条，GH 圆/环模型与大规模 BA 的稀疏数值线性代数就是同一个问题；反之，如果不先做“共享观测提升”，Schur 稀疏性就不会自然出现。[参考：第 2–5 节；R1, Eq. (29)–(30)；R4, Eq. (5)–(8)]

## 10. 对“GH 如何完成与 BA 同级别的大规模化”的严格回答

综合上文，可以把结论压缩成五条**必要且彼此闭环**的理论要求：

### 10.1 要求 A：exact GH 必须先做观测消元

大规模 GH 的第一步不是 Schur，而是
\[
W_i=(B_i\Sigma_{l_i l_i}B_i^{T})^{-1},
\qquad
\phi_i(\Delta x_i)=\frac12(c_i-J_i\Delta x_i)^{T}W_i(c_i-J_i\Delta x_i).
\]
这是 GH 的 exact reduction；若没有这一步，后面的系统仍含观测改正变量 \(v_i\)，既不适合 BA 的块结构，也不适合 PCG/Schur 的标准对象。[参考：R1, Eq. (8)–(10)；R2, Eq. (17)–(18), (25)–(26)]

### 10.2 要求 B：所有共享被改正观测都必须提升为参数先验

对任一共享可改正观测块 \(s_j\)，必须做精确变量代换

\[
y_j=s_j+v_{s_j},
\qquad
\frac12v_{s_j}^{T}\Sigma_{s_j}^{-1}v_{s_j}=
\frac12(y_j-s_j)^{T}\Sigma_{s_j}^{-1}(y_j-s_j).
\]

否则 \(\Sigma_{gg}=B\Sigma_{ll}B^{T}\) 会在观测侧引入跨因子相关，exact GH 的局部因子结构会被破坏。[参考：第 2 节推导；R2, Eq. (22)–(24)]

### 10.3 要求 C：若想完全复用 BA 的 Schur 理论，每个因子必须局部化为“一个全局块 + 一个局部块”

只有在这一条件下，约化 Hessian 才具有
\[
H=
\begin{bmatrix}
U & E\\
E^{T} & C
\end{bmatrix},
\qquad
U=\operatorname{blkdiag}(U_j),\quad
C=\operatorname{blkdiag}(C_i)
\]
的 BA 同型结构，Schur
\[
S=U-EC^{-1}E^{T}
\]
才具有经典“共同观测产生相机-相机边”的几何稀疏性。[参考：R4, Eq. (5)–(8)]

### 10.4 要求 D：大规模求解必须以 Schur/PCG/稀疏直接法为核心，而不是 dense normal equations

理论对象分别是  
\[
S=U-EC^{-1}E^{T},
\]
\[
M_J=
\begin{bmatrix}
U & 0\\
0 & C
\end{bmatrix},
\]
\[
M_{\omega}(P)=
\begin{bmatrix}
P & \omega E\\
0 & C
\end{bmatrix}
\begin{bmatrix}
P^{-1} & 0\\
0 & C^{-1}
\end{bmatrix}
\begin{bmatrix}
P & 0\\
\omega E^{T} & C
\end{bmatrix},
\]
以及隐式 matvec
\[
x_1=E^{T}x,\ x_2=C^{-1}x_1,\ x_3=Ex_2,\ x_4=Ux,\ Sx=x_4-x_3.
\]
这些是 exact GH 大规模化中真正应被实现和优化的线性代数核。[参考：R3, Eq. (16)–(19)；R4, Eq. (8)–(12)]

### 10.5 要求 E：必须明确区分 exact GH 与 approximate GH

以下任何一步一旦采用，就不再是 exact GH：  
\[
A(\hat l,\hat x)\approx A(l,x^a),\qquad
B(\hat l,\hat x)\approx B(l,x^a),
\]
\[
\Sigma_{gg}\approx \operatorname{Diag}(b_g^{T}\Sigma_{ll}b_g),
\qquad
W_i^{(k)}\approx W_i^{(1)}.
\]
这些近似可以提升效率，但理论上对应的是 suboptimal model，而不是原始 GH 极大似然问题。[参考：R2, CASE A–D]

## 11. 最终结论

对“GH 要完成类似 Ceres/SBA/大规模 BA 那样的大规模化，需要怎样的理论”这一问题，严格答案是：

1. **必须把 GH 先约化成 exact 的显式加权残差问题**，其权不是原始观测权，而是
   \[
   W_i=(B_i\Sigma_{l_i l_i}B_i^{T})^{-1}.
   \]
2. **必须把所有跨因子共享的被改正观测提升为参数块并施加随机先验**，否则 exact GH 的约束协方差会跨因子传播，破坏稀疏性。
3. **只有当每个因子被局部化为“一全局块 + 一局部块 + 一小观测块”时，GH 才能获得与经典 BA 完全同型的 Schur 补结构。**
4. **真正的大规模求解对象不是原始 GH KKT 系统，而是两层消元后的块稀疏 Hessian / reduced system；** 这时稀疏 Cholesky、AMD/ND 重排序、PCG、SSOR、implicit Schur matvec 等理论才原封不动成立。
5. **Gauge / datum 不是后处理问题，而是 large-scale GH 的先决条件；** 没有 datum，Hessian 与协方差都没有单一可逆意义。
6. **任何对 \(\Sigma_{gg}\) 的对角化、冻结，或在原始观测而非拟合观测处线性化，都属于近似 GH。**

因此，GH 的大规模化在理论上并不神秘：它不是“推翻 GH 改做 BA”，而是**先把 GH 做对，再把 exact GH 约化成 BA 可识别的块稀疏对象**。对你当前基于 GH(2014) 的圆/环靶标模型，这条路线尤其直接，因为单个 image–target 因子天然满足 BA 型局部性；真正需要补上的，不是几何模型，而是“共享 pose observation \(\to\) parameter prior”的严格重写，以及此后完整的 Schur / gauge / local-weight 更新理论闭环。[参考：综合 R1–R7]

---

## 参考文献

**R1.** Soheilian, B., & Brédif, M. (2014). *Multi-view 3D Circular Target Reconstruction with Uncertainty Analysis*. ISPRS Annals of the Photogrammetry, Remote Sensing and Spatial Information Sciences, II-3, 143–148. DOI: 10.5194/isprsannals-II-3-143-2014.  

**R2.** Schneider, J., Stachniss, C., & Förstner, W. (2017). *On the Quality and Efficiency of Approximate Solutions to Bundle Adjustment with Epipolar and Trifocal Constraints*. ISPRS Annals of the Photogrammetry, Remote Sensing and Spatial Information Sciences, IV-2/W3, 81–88. DOI: 10.5194/isprs-annals-IV-2-W3-81-2017.  

**R3.** Triggs, B., McLauchlan, P. F., Hartley, R. I., & Fitzgibbon, A. W. (2000). *Bundle Adjustment — A Modern Synthesis*. In B. Triggs, A. Zisserman, & R. Szeliski (Eds.), *Vision Algorithms: Theory and Practice* (LNCS 1883, pp. 298–372). Springer. DOI: 10.1007/3-540-44480-7_21.  

**R4.** Agarwal, S., Snavely, N., Seitz, S. M., & Szeliski, R. (2010). *Bundle Adjustment in the Large*. In *European Conference on Computer Vision* (LNCS 6312, pp. 29–42). Springer. DOI: 10.1007/978-3-642-15552-9_3.  

**R5.** Lourakis, M. I. A., & Argyros, A. A. (2009). *SBA: A Software Package for Generic Sparse Bundle Adjustment*. ACM Transactions on Mathematical Software, 36(1), Article 2. DOI: 10.1145/1486525.1486527.  

**R6.** Amestoy, P. R., Davis, T. A., & Duff, I. S. (1996). *An Approximate Minimum Degree Ordering Algorithm*. SIAM Journal on Matrix Analysis and Applications, 17(4), 886–905. DOI: 10.1137/S0895479894278952.  

**R7.** Hu, Y., & Fang, X. (2023). *Linear Estimation under the Gauss–Helmert Model: Geometrical Interpretation and General Solution*. Journal of Geodesy, 97, Article 44. DOI: 10.1007/s00190-023-01737-x.  

**R8.** Kanatani, K., & Niitsuma, H. (2012). *Optimal Computation of 3-D Similarity: Gauss-Newton vs. Gauss-Helmert*. Computational Statistics & Data Analysis, 56(12), 4470–4483. DOI: 10.1016/j.csda.2012.03.014.  
