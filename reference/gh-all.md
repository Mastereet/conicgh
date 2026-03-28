
# gh-all：同心圆/圆环靶标的模型端联合优化与稀疏求解——从同心投影约束、exact GH 到几何 refinement 的纯理论闭环

## 0. 写作约定与引用层级

本文只做“纯理论闭环”讨论。文中公式分成两类：其一是**文献原式**，会明确标注出处与式号；其二是**由已引原式直接代数改写的建模式**，会明确写成“由……直接推出”，不把它伪装成原论文原式。凡是已经在你提供的三份笔记里系统出现过的理论，我同时用 [U1]–[U3] 标注二级出处，但主出处仍以原始论文或教材为准。这样做的原因是：你要求“若理论已出现在给定 `xxx.md` 中，也必须引用它”；同时你又要求参考文献可检索，因此正文一律采用“原始文献 + 你的笔记”双层标引。 [U1][U2][U3]

## 1. 问题设定与两类参数化

设第 \(j\) 个相机的投影矩阵写成
\[
P_j = K_j R_j [\,I_3\;-\!S_j\,], \qquad M_j := K_j R_j,
\]
其中 \(K_j\) 为内参，\(R_j\) 为旋转，\(S_j\) 为投影中心。设同心双圆/圆环靶标在三维中共享圆心 \(C\in\mathbb R^3\)，共享单位法向 \(n\in\mathbb R^3\), \(\|n\|=1\)，内外半径分别为 \(\rho_{\mathrm{in}},\rho_{\mathrm{out}}\)。若沿 Soheilian–Brédif 的 3D 圆参数化，把半径缩放法向记为 \(N=\rho n\)，则双圆可写成
\[
N_{\mathrm{out}}=\rho_{\mathrm{out}} n,\qquad
N_{\mathrm{in}}=\rho_{\mathrm{in}} n.
\]
这等价于“共享圆心 + 共面 + 同心 + 已知半径”的全部几何约束；它正是 GH(2014) 单圆状态 \((C,N)\) 对同心双圆的直接 specialization。 [P1, Eq. (23)–(27); U2, §6.1–6.4]

在表示层面，本文区分两种互补参数化。**初始化层**更适合使用平面-单应表示：在靶标平面坐标系中把共享圆心放到原点，则第 \(k\in\{\mathrm{out},\mathrm{in}\}\) 个圆的平面点二次曲线可写为
\[
C_k=\operatorname{diag}(1,1,-\rho_k^2),\qquad
C_k^*=\operatorname{diag}(\rho_k^2,\rho_k^2,-1),
\]
其像由平面单应 \(H_j\) 给出
\[
Q_{j,k}\sim H_j^{-T} C_k H_j^{-1},\qquad
E_{j,k}^*\sim H_j C_k^* H_j^T .
\]
**联合优化层**更适合使用三维圆状态表示：直接以 \((C,n)\) 或 \((C,N_{\mathrm{out}})\) 作为 target block，并把每幅图像中的相机状态作为 camera block。前者利于单视图同心几何初始化，后者利于 exact GH 与 Schur 稀疏化；两者由圆/圆锥曲线的标准投影与平面单应理论严格等价。 [P1, Eq. (26)–(30); P5, Ch. 8 & Ch. 13; U2, §6; U1, §9]

## 2. 单视图前端：从轮廓点到不确定双对偶椭圆

若前端要把每条边界变成可进入 GH 后端的观测，Soheilian–Brédif 采用的是二维椭圆 GH 拟合。对一条边界，未知椭圆参数 \(x=(a,b,c,d,e,f)^T\)，观测轮廓点
\[
l=(x_1,y_1,\ldots,x_n,y_n)^T,
\]
约束写成
\[
f(x,l)=ax^2+2bxy+cy^2+2dx+2ey+f=0,\qquad
f_c(x)=ac-b^2-1=0.
\]
GH 线性化为
\[
A\delta + Br + w = 0,\qquad D\delta + w_c = 0,
\]
并以观测残差最小化
\[
\Phi = r^T C_r^{-1} r + 2k^T(A\delta+Br+w)+2k_c^T(D\delta+w_c)
\]
求解。由此得到
\[
\begin{bmatrix}N&D^T\\D&0\end{bmatrix}
\begin{bmatrix}\hat\delta\\\hat k_c\end{bmatrix}
+
\begin{bmatrix}u\\w_c\end{bmatrix}=0,\qquad
\hat r=-C_rB^TM(A\hat\delta+w),
\]
其中
\[
u=A^T M w,\qquad N=A^T M A,\qquad M=(BC_rB^T)^{-1}.
\]
这套公式是 GH(2014) 的原始二维椭圆估计模型，不是推测式。 [P1, Eq. (4)–(10); U2, §4.1]

若对归一化椭圆 \(E_0\) 采用 GH(2014) 的对偶归一方式 \(E_{0,33}^*=1\)，则

\[
E_0^*=
\begin{bmatrix}
cf-e^2 & de-bf & be-cd\\
de-bf & af-d^2 & bd-ae\\
be-cd & bd-ae & 1
\end{bmatrix},
\]

并有
\[
\operatorname{vec5}(E_0^*)=
(cf-e^2,\;de-bf,\;af-d^2,\;be-cd,\;bd-ae)^T.
\]

一阶不确定度传播为
\[
\Sigma_{\operatorname{vec5}(E_0^*)}=
J_{\mathrm{dual}}\,
\Sigma_{\operatorname{vec6}(E_0)}
J_{\mathrm{dual}}^T,
\]
其中 \(J_{\mathrm{dual}}\) 由 GH(2014) 式 (18) 给出。再经 denormalization
\[
E^* = M_{\mathrm{den}} E_0^* M_{\mathrm{den}}^T,
\]
得到每条边界的观测 \(\bigl(\operatorname{vec5}(E^*),\Sigma_{\operatorname{vec5}(E^*)}\bigr)\)。因此，对双圆/圆环靶标，前端只需对外边界和内边界各执行一次，即可得到
\[
y_{j,\mathrm{out}}=\bigl(\operatorname{vec5}(E^*_{j,\mathrm{out}}),\Sigma_{j,\mathrm{out}}\bigr),\qquad
y_{j,\mathrm{in}}=\bigl(\operatorname{vec5}(E^*_{j,\mathrm{in}}),\Sigma_{j,\mathrm{in}}\bigr).
\]
这是 exact GH 后端最自然的图像观测接口。 [P1, Eq. (14)–(22); U2, §3–4]

若内外边界由同一检测器、同一轮廓点集合或同一子像素拟合过程联合给出，则每个 image–target 对的观测协方差在严格理论上应写成
\[
\Sigma_{l_{ij}l_{ij}}=
\begin{bmatrix}
\Sigma_{\mathrm{out}} & \Sigma_{\mathrm{out,in}}\\
\Sigma_{\mathrm{in,out}} & \Sigma_{\mathrm{in}}
\end{bmatrix},
\]
而不是默认块对角。因为一旦内外边界共享底层像素、梯度或阈值过程，这两个 conic observation 往往统计相关；若直接删去 \(\Sigma_{\mathrm{out,in}}\)，就已经进入 Schneider 等所讨论的“忽略约束相关性”的近似 GH，而不再是 exact GH。 [P2, Eq. (16), (21), (27); U1, §9.3, §10.5]

## 3. 同心圆投影约束怎样给出稳定法向与初始单应结构

### 3.1 真实投影圆心不能用椭圆中心代理

对透视成像下的圆，图像椭圆中心一般不等于空间圆心的真实投影，这是 eccentricity 的根源。Hao 等给出投影椭圆中心 \((x_{ec},y_{ec})\) 的显式表达
\[
x_{ec}=\frac{2cd-be}{b^2-4ac},\qquad
y_{ec}=\frac{2ae-bd}{b^2-4ac},
\]
并进一步证明当世界圆由平面单应投影时，
\[
x_{ec}=\frac{C+r^2D}{A+r^2B},\qquad
y_{ec}=\frac{E+r^2F}{A+r^2B},
\]
因此椭圆中心显式依赖圆半径 \(r\)。这说明：即便世界中两圆严格同心，它们像中的两条椭圆中心一般也不重合，更不必等于真实投影圆心。于是“把椭圆中心当圆心投影”在理论上是有偏的。 [P9, Eq. (2)–(7); U2, §5.4; U3, §7]

Liebold–Maas 从扩展共线方程角度给出同一事实的另一种写法。若圆心在相机坐标系为 \((X_{C,\mathrm{cam}},Y_{C,\mathrm{cam}},Z_{C,\mathrm{cam}})\)，相机主距为 \(c\)，半径为 \(R_C\)，圆平面法向在相机系为 \(n_{\mathrm{cam}}=(n_x,n_y,n_z)^T\)，则图像椭圆中心满足

\[
x_{\mathrm{ell},c}=
x_p
c\,
\frac{X_{C,\mathrm{cam}}Z_{C,\mathrm{cam}}+R_C^2 n_x n_z}
{Z_{C,\mathrm{cam}}^2-R_C^2(n_x^2+n_y^2)},
\]

\[
y_{\mathrm{ell},c}=
y_p-
c\,
\frac{Y_{C,\mathrm{cam}}Z_{C,\mathrm{cam}}+R_C^2 n_y n_z}
{Z_{C,\mathrm{cam}}^2-R_C^2(n_x^2+n_y^2)}.
\]
这里半径 \(R_C\) 与法向 \(n_{\mathrm{cam}}\) 直接进入中心偏移，故若几何阶段仍以椭圆中心为主要观测，圆心误差会残留系统偏差；这正是“法向已好而圆心未同步改善”的理论原因。 [P10, Eq. (5)–(6); U3, §7]

### 3.2 同心双圆可以恢复真实投影圆心与半径比

Wang–Chern–Alexa 证明：若 \(Q_1,Q_2\) 是两条像椭圆的**点二次曲线矩阵**，且它们来自一对透视下的同心圆，则可在 conic pencil 中求解
\[
\det(-\lambda Q_1+Q_2)=0,
\]
等价地定义
\[
A:=Q_2 Q_1^{-1}.
\]
该方程是一个特征值问题；若 \(u_3\) 是与分离特征值 \(\lambda_3\) 对应的特征向量，则真实投影圆心为
\[
p = Q_1^{-1}u_3.
\]
同时，在无噪声理想情形下有
\[
\lambda_1:\lambda_2:\lambda_3 = 1:1:R^2/r^2,
\]
在噪声情形下可用文中对称化公式估计 \(R/r\)。所以：同心双圆不仅给出“圆心的真实投影”而非椭圆中心代理，还把已知半径比变成了一个天然的一致性检验量。 [P8, §4.2.1–4.2.2, Eq. (3); U2, §5.2]

由上式还可直接得到两个边界条件。第一，当 \(R/r\to 1\) 时，\(\lambda_3\) 与 \(\lambda_{1,2}\) 的谱间隔变小，中心恢复会变得数值敏感；因此如果内外半径差过小，则“同心双圆比单圆更强”在数值上会被削弱。第二，当视角近似仿射、两条像椭圆接近同心同轴时，真实投影圆心与椭圆中心差异变小，但与此同时平面法向由 vanishing line 表示会趋于无穷远，法向初始化反而更病态。这两个结论不是额外经验，而是由特征值比例式与 vanishing line 的几何含义直接推出。 [P8, §4.2; P7, §3–4; 由前述文献公式直接推出]

### 3.3 同心投影还能直接恢复支撑平面的无穷远线

Huang–Zhang–Cheung 证明：两条同心圆的像椭圆存在无穷多个 common self-polar triangles，并且它们满足两条关键性质：其一，所有 self-polar triangles 共享一个公共顶点；其二，该公共顶点的对边都落在同一条直线上，而这两个对象恰好分别对应**真实投影圆心**与**支撑平面的无穷远线**。文中还给出 pole–polar 关系
\[
\ell = \lambda_1 C_1 o = \lambda_2 C_2 o,
\]
其中 \(o\) 是圆心，\(\ell\) 是支撑平面的无穷远线，\(C_1,C_2\) 是平面中两条同心圆的 conic matrices。这个结果非常重要，因为它说明：同心双圆并不是“多了一条边界”这么简单，而是直接把平面 affine 结构的核心量 \(l_\infty\) 编码进了单视图几何。 [P7, Prop. 1, Property 1–2, Eq. (4), Eq. (7)–(8); U2, §5.3]

一旦单视图中恢复出 \(p_j\) 与 \(l_{\infty,j}\)，平面单应结构的初始化就有了明确的 projective 支撑。在以共享圆心为原点的平面坐标系中，
\[
o_\pi = (0,0,1)^T,\qquad \ell_{\infty,\pi}=(0,0,1)^T,
\]
从而任一 plane-to-image homography \(H_j\) 必须满足
\[
p_j \sim H_j o_\pi = H_j e_3,\qquad
l_{\infty,j} \sim H_j^{-T}\ell_{\infty,\pi}=H_j^{-T} e_3 .
\]
这不是额外假设，而是平面单应下“点按 \(H\) 变换、线按 \(H^{-T}\) 变换”的直接结论。因此，\(p_j\) 给出 \(H_j\) 的第三列方向，\(l_{\infty,j}\) 给出 \(H_j^{-1}\) 的第三行方向；再结合双 conic 的拟合，即可形成一个高度结构化的 homography 初始化问题。 [P5, Ch. 2 & Ch. 13; P7, §3–4; 由单应变换规则直接推出]

### 3.4 从 vanishing line 到稳定法向

对已标定相机，图像线 \(l\) 的反投影解释平面在相机坐标系中的法向与 \(K^T l\) 成正比；当 \(l=l_{\infty,j}\) 为目标平面的无穷远线时，这个解释平面与目标支撑平面平行，故
\[
n_j \sim K_j^T l_{\infty,j}.
\]
因此，single-view concentric geometry 给出的不只是一个“中心点初值”，还直接给出了法向的 projective 初始化。多视图情形下，可把各视图的 \(n_j^{(0)}\) 通过黎曼均值或加权单位向量平均汇总成全局法向初值 \(n^{(0)}\)，再进入联合优化。这一组织方式与“先用同心投影约束得到稳定法向，再让圆心进入几何 refinement”的策略完全一致。 [P5, Ch. 8; P7, §4; U3, §11]

一个更具体的初始化建模式因此自然出现：对每个视图 \(j\)，在已知 \((p_j,l_{\infty,j})\) 后，可用
\[
\min_{H_j,\gamma_{j,\mathrm{out}},\gamma_{j,\mathrm{in}}}
\sum_{k\in\{\mathrm{out},\mathrm{in}\}}
\left\|
E^*_{j,k,\mathrm{obs}}-\gamma_{j,k}H_j C_k^* H_j^T
\right\|_F^2
\]
作为 plane homography 的结构化初始化准则，并同时施加
\[
H_j e_3 \sim p_j,\qquad H_j^{-T}e_3 \sim l_{\infty,j}.
\]
上式不是某篇论文直接写出的“原始最优式”，而是由 dual conic projective transform 与前述 \(p_j,l_{\infty,j}\) 约束直接组合得到的初始化准则；它的意义是把“同心几何先验”与“已知双圆半径”在单视图层面用统一变量 \(H_j\) 表达。 [P5, Ch. 13; P7, §4; P8, §4.2; 由已引文献公式直接构造]

## 4. world circle \(\rightarrow\) image conic/contour 的严格残差

### 4.1 3D 圆到像对偶二次曲线：exact GH 的主残差

Soheilian–Brédif 用 dual quadric 表示 3D 圆。若圆心为 \(C\)，半径缩放法向为 \(N\)，则 3D 圆的 dual quadric 为

\[
Q^*=
\begin{bmatrix}
CC^T+NN^T-\|N\|^2I_3 & C\\
C^T & 1
\end{bmatrix}=
\begin{bmatrix}
[N]_\times^2 & 0\\
0 & 0
\end{bmatrix}+
\begin{bmatrix}C\\1\end{bmatrix}
\begin{bmatrix}C\\1\end{bmatrix}^T.
\]

其像对偶二次曲线满足

\[
E^*=P Q^* P^T
   = M\Big((C-S)(C-S)^T+[N]_\times^2\Big)M^T,
\]
逐元素写成
\[
E^*_{ij}=((C-S)\cdot M_i)((C-S)\cdot M_j)-(N\times M_i)\cdot(N\times M_j).
\]
这组公式是 GH(2014) 三维圆投影模型的核心。 [P1, Eq. (23)–(27); U2, §6.1–6.2]

对双圆/圆环靶标，只需代入
\[
N_k=\rho_k n,\qquad k\in\{\mathrm{out},\mathrm{in}\},
\]
便得到
\[
E^*_{j,k}=
M_j\Big((C-S_j)(C-S_j)^T+[\rho_k n]_\times^2\Big)M_j^T .
\]
于是第 \(j\) 视图的内外边界不是两套互相独立的模型，而是同一组 \((C,n)\) 通过两个固定半径 \(\rho_k\) 派生的两个分支。这恰好把“共享圆心、共面、同心、已知半径”全部压缩成单一 forward model。 [P1, Eq. (26)–(27); U2, §6.3]

GH(2014) 把像对偶椭圆观测 \(E^*_{\mathrm{obs}}\) 与预测对偶椭圆 \(E^*\) 的一致性写成五维隐式约束
\[
F(E^*,E^*_{\mathrm{obs}})=
\operatorname{vec5}(E^*)-
E^*_{33}\operatorname{vec5}(E^*_{\mathrm{obs}})
=0.
\]
因此对每个 image–target 对的双圆观测，exact GH 的联合 conic residual 可写为
\[
F_{j,\mathrm{out}}(C,n,S_j,M_j,E^*_{j,\mathrm{out,obs}})=0,\qquad
F_{j,\mathrm{in}}(C,n,S_j,M_j,E^*_{j,\mathrm{in,obs}})=0,
\]
或者堆叠成一个 10 维联合因子。只要联合协方差 \(\Sigma_{l_{ij}l_{ij}}\) 被完整保留，上述写法就是严格的双分支联合 GH，而不是“两个单圆结果的事后拼接”。 [P1, Eq. (28)–(30); U2, §6.4–6.7; U1, §9.3]

### 4.2 Jacobian 结构：为什么双圆不需要重新发明导数

GH(2014) 已给出单圆因子的关键导数：
\[
\frac{\partial F}{\partial \operatorname{vec5}(E^*_{\mathrm{obs}})}=-E^*_{33}I_5,
\qquad
\frac{\partial F}{\partial \operatorname{vec6}(E^*)}=
\bigl[I_5\;-\operatorname{vec5}(E^*_{\mathrm{obs}})\bigr],
\]
\[
\frac{\partial E^*_{ij}}{\partial C}=
(C-S)^TA_{ij},
\qquad
\frac{\partial E^*_{ij}}{\partial N}=
N^T\!\Big(A_{ij}-(2M_i^TM_j)I_3\Big),
\]
其中
\[
A_{ij}=M_iM_j^T+M_jM_i^T .
\]
对同心双圆，只需把 \(N\leftarrow \rho_k n\) 代入即可；若以 \(n\) 为优化变量，则
\[
\frac{\partial F_{j,k}}{\partial n}=
\rho_k\,
\frac{\partial F}{\partial N}\Big|_{N=\rho_k n}.
\]
因此，双圆模型并不需要重新推导一套全新的投影 Jacobian；它只是把 GH 单圆 Jacobian 作为模板复制两份，再用已知半径进行链式法则缩放。 [P1, Eq. (31)–(35); U2, §6.6]

### 4.3 从 conic residual 过渡到 contour residual：几何阶段的主目标

如果后端继续停留在 conic-space，那么最自然的量是 \(\operatorname{vec5}(E^*_{\mathrm{obs}})\) 的 GH 残差；但这并不直接等价于“圆心几何误差最小”。当目标转向**圆心 refinement**时，更合适的是 contour-space 残差。设第 \(j,k\) 分支的预测像曲线记为
\[
\mathcal E_{j,k}(\theta)=
\left\{
\pi\!\left(P_j X_k(\phi;\theta)\right)\;:\;\phi\in[0,2\pi)
\right\},
\]
其中 \(\theta\) 包含 \(C,n,S_j,\ldots\)，而
\[
X_k(\phi;\theta)=
C+\rho_k\big(u\cos\phi+v\sin\phi\big),\qquad
u,v\perp n,\ \|u\|=\|v\|=1.
\]
则真正的投影几何残差应写成观测轮廓点到预测曲线的欧氏距离
\[
J_{\mathrm{geo}}(\theta)=
\sum_{j,k,t}
w_{jkt}\,
d^2\!\bigl(\tilde x_{jkt},\mathcal E_{j,k}(\theta)\bigr),
\]
这就是“world circle \(\rightarrow\) image contour”的模型端几何误差。其统计与几何动机来自 ODR/MLE 文献，而不是来自代数 conic fitting 文献。 [P11; P12; P15; U3, §5]

若在实现上需要 एक个比 full ODR 更轻的过渡层，则可使用点-二次曲线的代数残差
\[
r^{\mathrm{alg}}_{jkt}=
\tilde x_{jkt}^T Q_{j,k}\tilde x_{jkt},
\qquad Q_{j,k}=(E^*_{j,k})^{-1},
\]
以及其一阶 Sampson/AML 近似
\[
r^{\mathrm{sam}}_{jkt}=
\frac{\bigl(\tilde x_{jkt}^T Q_{j,k}\tilde x_{jkt}\bigr)^2}
{\left\|\nabla_{(u,v)}
\bigl(\tilde x^TQ_{j,k}\tilde x\bigr)\right\|_2^2},
\qquad
\nabla_{(u,v)}(\tilde x^TQ\tilde x)=2\bigl((Q\tilde x)_1,(Q\tilde x)_2\bigr)^T .
\]
这里第一式只是点落在 conic 上的入射条件，第二式是其一阶几何近似；它们可以作为 contour-space ODR 之前的 bridge，但不应被误认为“最终无偏几何目标”。 [P17; P18; U3, §9]

## 5. 共享圆心、共面、同心的约束如何进入联合优化

最紧凑的硬约束写法是
\[
C_{\mathrm{out}}=C_{\mathrm{in}}=:C,\qquad
N_{\mathrm{out}}=\rho_{\mathrm{out}}n,\qquad
N_{\mathrm{in}}=\rho_{\mathrm{in}}n,\qquad
\|n\|=1.
\]
等价地，也可以选单一变量 \(N_{\mathrm{out}}\) 并写成
\[
N_{\mathrm{in}}=\alpha N_{\mathrm{out}},\qquad
\alpha=\frac{\rho_{\mathrm{in}}}{\rho_{\mathrm{out}}},\qquad
\|N_{\mathrm{out}}\|^2=\rho_{\mathrm{out}}^2.
\]
前一种写法在几何上更直观，后一种写法更贴近 GH(2014) 的原始单圆参数化。二者是严格等价的。 [P1, Eq. (23)–(24); U2, §6.3; U1, §9.3]

若改用 plane-chart 表示，则上述约束会“自动内生化”：把共享圆心设为平面原点，把支撑平面设为 \(Z_\pi=0\)，则双圆只剩两条固定半径的 plane conics
\[
C_{\mathrm{out}}=\operatorname{diag}(1,1,-\rho_{\mathrm{out}}^2),\qquad
C_{\mathrm{in}}=\operatorname{diag}(1,1,-\rho_{\mathrm{in}}^2).
\]
此时“共享圆心 + 共面 + 同心”不再需要额外方程，而是被吸收到状态表示本身；所有约束仅通过 \(H_j\) 的 projective action 进入图像。故从软件设计看，plane-chart 参数化适合**初始化与局部单视图推理**，而 \((C,n)\) 参数化适合**多视图全局联合求解**。 [P5, Ch. 2 & Ch. 13; U2, §6; U3, §11]

必须注意的边界是 gauge。若相机外参、target pose 与世界坐标均未知，而又没有任何 pose prior、datum constraint 或已知世界基准，则问题至少具有一部分欧氏/相似 gauge，自然导致 Hessian 奇异。圆半径已知能固定**尺度**，但不能单独固定整体刚体 gauge；因此联合优化中仍需通过相机先验、固定一帧、固定一 target frame 或等价 datum 约束来消除剩余 gauge。 [P3, §9.1–§9.2; U1, §7]

## 6. 为什么几何阶段应固定或轻度锚定法向，只放开圆心、平移与必要 nuisance

### 6.1 “法向先稳、圆心后修”的理论原因

Kim–Gurdjos–Kweon 以及后续同心圆文献的共同信息是：同心圆投影约束首先强化的是平面 affine / metric 结构，因此它对法向和单应结构最敏感。另一方面，单圆姿态误差分析表明，姿态更强地受椭圆“形状信息”控制，而圆心更强地受 eccentricity、中心代理量与最终代价函数控制。于是“同心约束先明显改善法向，但圆心未同步改善”并不反常，反而是与观测敏感性分工一致的现象。 [P6; P7; U3, §2, §13]

从第 3 节的 eccentricity 公式看，圆心偏差与半径、法向、深度同时耦合，而 shape consistency 对法向的贡献先于 center proxy 的消偏。因此，如果第二阶段仍让法向、圆心、平移、所有 nuisance 完全自由地一起跑，一个常见结果是：优化会把部分圆心残差重新交易成法向漂移，削弱 Stage-A 已经得到的 normal gain。反过来，如果把法向硬固定或软锚定，圆心误差就会被迫主要通过中心/平移方向来解释，更符合 geometry-refinement 的目标分工。这个结论不是经验口号，而是由 eccentricity 有偏性与参数耦合直接推出。 [P9, Eq. (6)–(9); P10, Eq. (5)–(6); U3, §10–§11]

### 6.2 硬固定与软锚定的两种严格写法

若 Stage-A 的法向初值 \(n^{(0)}\) 已很可靠，则几何 refinement 可直接采用**硬固定**
\[
n \equiv n^{(0)},
\]
并只优化
\[
\theta_{\mathrm{free}}=
\bigl(C,\;\{\Delta t_j\}_{j=1}^m,\;\eta\bigr),
\]
其中 \(\Delta t_j\) 表示相机平移或 target-translation 的可调部分，\(\eta\) 表示必要 nuisance 参数。此时几何阶段的 Hessian 会显著缩小，而且 Jacobian 不再含旋转/法向列，数值上更稳定。这个 restricted optimization 不是近似 GH 的替代物，而是“先 conic-space exact GH，后 contour-space restricted geometry”两阶段闭环中的第二阶段。 [U3, §11; U1, §10]

若 \(n^{(0)}\) 仍有有限不确定度，则更稳妥的是**软锚定**
\[
\min_{\theta}
J_{\mathrm{geo}}(\theta)
+
\lambda_n \|n-n^{(0)}\|_{W_n}^2
\]
或等价地以 GH / MAP 形式把 \(n^{(0)}\) 当作高斯先验。这里 \(\lambda_n\) 或 \(W_n\) 的意义不是“再发明一个拍脑袋权重”，而是把 Stage-A 给出的 normal confidence 以先验方式传递到 Stage-B。若 \(W_n\) 可由 Stage-A 协方差传播得到，则这个锚定仍然是统计一致的；若只能经验设定，则它只是受文献动机支撑的 regularized restricted LS。 [P3, §6 & §9; P14; U3, §5, §11]

### 6.3 几何阶段里允许什么 nuisance 参数

在你的问题里，最值得保留的 nuisance 参数不是半径本身——因为 \(\rho_{\mathrm{out}},\rho_{\mathrm{in}}\) 已知——而是**反光内边界的有效偏移**、**未完全校正的畸变补偿**，以及必要时的**每视图边界偏置**。一种最小而理性的写法是引入
\[
\rho_{j,k}^{\mathrm{eff}}=\rho_k+\delta\rho_{j,k},
\qquad
\delta\rho_{j,k}\sim\mathcal N(0,\sigma_\rho^2),
\]
把 \(\delta\rho_{j,k}\) 仅用于吸收反光内圈或阈值导致的系统轮廓偏移；如果数据质量很好，则应默认 \(\delta\rho_{j,k}\equiv 0\)。之所以不建议一开始就把大量 nuisance 全放开，是因为它们会重新稀释圆心方向的可辨识性。 [P10; U2, §8.6; U3, §10]

若 nuisance 参数在线性子问题中是可分离的，则可进一步采用 variable projection。最典型的原型是同心圆 ODR：
\[
J_{\mathrm{geo}}(c,\{R_i\})=
\sum_{i=1}^m\sum_{j=1}^{n_i}
w_{ij}\bigl(\|x_{ij}-c\|-R_i\bigr)^2.
\]
固定 \(c\) 后，对 \(R_i\) 求偏导并令其为零可得
\[
R_i^\star(c)=
\frac{\sum_{j=1}^{n_i} w_{ij}\|x_{ij}-c\|}
{\sum_{j=1}^{n_i} w_{ij}}.
\]
把它代回得到 reduced objective \(J_{\mathrm{red}}(c)\)。这个闭式消元本身只是由 ODR 目标直接求导得到，但其“先消去易分离 nuisance，再突出中心变量”的思想正是 variable projection 的标准精神。对“法向已稳、圆心待修”的问题，这一思想很适合用来消去每边界的轻量 nuisance。 [P12; P13; P14; U3, §6]

## 7. exact GH 到 sparse Schur：稀疏求解的严格闭环

### 7.1 exact GH 的线性化与观测消元

Schneider–Stachniss–Förstner 给出的 GH 线性化写成
\[
g(\hat l,\hat x)
\approx
g(l,x^a)+A\Delta x+B^Tv=0,
\]
并定义约束协方差
\[
\Sigma_{gg}=B^T\Sigma_{ll}B = W_{gg}^{-1}.
\]
于是每次线性化步先解
\[
A^TW_{gg}A\,\Delta x=
A^TW_{gg}c_g,\qquad c_g=-g(l,x^a),
\]
再恢复观测改正
\[
\Delta c_l=\Sigma_{ll}BW_{gg}(c_g-A\Delta x)-(\hat l^a-l).
\]
这说明 GH 在线性层面是可以把观测改正**精确消去**的，而消去后的权不是原始观测权，而是经 \(B\Sigma_{ll}B^T\) 推送后的约束权。 [P2, Eq. (14)–(18); U1, §1, §10.1]

对 Soheilian–Brédif 型圆/椭圆 GH 因子，这个 exact reduction 直接给出每个 image–target 局部因子的显式二次型
\[
\phi_{ij}(\Delta x_{ij})=
\frac12(c_{ij}-J_{ij}\Delta x_{ij})^T
W_{ij}
(c_{ij}-J_{ij}\Delta x_{ij}),
\qquad
W_{ij}=(B_{ij}\Sigma_{l_{ij}l_{ij}}B_{ij}^T)^{-1}.
\]
如果内外边界被并成 10 维联合因子，则 \(W_{ij}\) 是一个局部小而稠密的 \(10\times 10\) 或近似同阶矩阵；如果把内外分支拆成两个因子且忽略交叉协方差，则只是近似模型。**局部稠密不等于全局不稀疏**；大规模稀疏性看的是 \(J_{ij}\) 的块支持，而不是 \(W_{ij}\) 是否对角。 [P1, Eq. (31)–(35); P2, Eq. (16), (21), (27); U1, §3]

### 7.2 共享观测必须提升为参数块并加先验

GH 大规模化最容易被忽略的一点是：若相机位姿、内参或时间偏移既“被多个因子共享”，又仍被放在观测侧当作“可改正观测”，则 \(\Sigma_{gg}=B\Sigma_{ll}B^T\) 会把这种共享观测诱导成跨因子的约束相关，进而破坏局部因子独立性。因此，大规模 exact GH 必须做变量提升：
\[
y_j=s_j+v_{s_j},
\]
把原本的观测改正代价
\[
\frac12 v_{s_j}^T\Sigma_{s_js_j}^{-1}v_{s_j}
\]
等价改写成参数先验
\[
\frac12 (y_j-s_j)^T\Sigma_{s_js_j}^{-1}(y_j-s_j).
\]
这一步是严格双射变量代换，不是近似；它的意义是把“共享观测”改写为“共享参数 + 随机先验”，从而恢复 BA 式的几何稀疏性。 [P2, §5.1–§5.2; U1, §2, §10.2]

因此，对双圆/圆环的联合优化，如果每个 image–target 因子只依赖**一幅图像的相机块**与**一个 target 的圆/平面块**，则观测消元后全局 Hessian 具有标准块结构
\[
H=
\begin{bmatrix}
U & E\\
E^T & C
\end{bmatrix},
\]
其中 \(U\) 是相机块，\(C\) 是 target 块，\(E\) 是相机–target 耦合块。这时才能无缝复用 BA 的 Schur、稀疏 Cholesky、PCG 与预条件理论。 [P4, Eq. (6)–(12); U1, §4–§6]

### 7.3 Schur 补、PCG 与 gauge 处理

在块系统
\[
\begin{bmatrix}
U & E\\
E^T & C
\end{bmatrix}
\begin{bmatrix}
\Delta y\\
\Delta z
\end{bmatrix}=
\begin{bmatrix}
b_y\\
b_z
\end{bmatrix}
\]
中，只要 \(C\) 可逆，就可消去 target block
\[
\Delta z=C^{-1}(b_z-E^T\Delta y),
\]
得到 reduced system
\[
S\Delta y=r,\qquad
S:=U-EC^{-1}E^T,\qquad
r:=b_y-EC^{-1}b_z.
\]
Agarwal 等指出，\(S\) 的块 \(S_{ab}\) 非零，当且仅当两个 camera blocks 通过至少一个共享 target block 相连；这正是 bundle graph 的几何稀疏性。对同心圆/圆环问题，target block 可以是“单个圆心-法向块”，也可以是“整个 ring-target 块”。 [P4, Eq. (7)–(8); U1, §5]

当 \(S\) 太大而不宜显式构造时，仍可用 implicit Schur matvec
\[
x_1=E^Tx,\qquad
x_2=C^{-1}x_1,\qquad
x_3=Ex_2,\qquad
x_4=Ux,\qquad
Sx=x_4-x_3,
\]
从而在不显式组装 \(S\) 的情况下运行 PCG。对应的 generalized SSOR 预条件
\[
M_\omega(P)=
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
\omega E^T & C
\end{bmatrix}
\]
在 \(\omega=1\) 时与对 reduced system 使用预条件 \(P\) 等价；这说明 Schur 补不仅是“消元技巧”，也是预条件思想。 [P4, Eq. (10)–(12); U1, §6]

但所有这些稀疏线性代数都必须在 datum/gauge 明确后才有单一意义。Triggs 等证明，对 gauge 方向矩阵 \(G\)，有
\[
g^T G = 0,\qquad HG=0,
\]
故 Hessian 在 gauge 方向上必然奇异；同时
\[
\text{covariance matrices are gauge-dependent.}
\]
因此，若没有已知 pose priors、固定 target frame、固定首相机或等价 datum，Schur 系统与协方差恢复都不应被当作普通可逆问题来对待。已知圆半径只固定尺度，不自动消除全部刚体 gauge。 [P3, §9.2, Eq. (28)–(36); U1, §7]

### 7.4 exact GH 与 approximate GH 的边界

若每轮都按当前线性化点重算 \(A,B,\Sigma_{gg}\)，保留 full local correlation，并以 fitted observations 参与再线性化，则这是 exact GH；但一旦采用
\[
A(\hat l,\hat x)\approx A(l,x^a),\qquad
B(\hat l,\hat x)\approx B(l,x^a),
\]
或
\[
\Sigma_{gg}\approx \operatorname{Diag}(b_g^T\Sigma_{ll}b_g),
\]
或者冻结第一轮 \(W_{gg}\) 不再更新，则都已进入 Schneider 等明确讨论的近似 CASE A–D。对工程系统，这些近似可能可接受；但对你要求的“严格理论闭环”，它们必须被显式标成 approximate GH，而不能与 exact GH 混称。 [P2, §5.2, Eq. (27); U1, §8, §10.5]

## 8. 针对当前任务的推荐理论闭环

把前述各节合并，针对你当前“模型端联合优化 + 稀疏求解”的目标，最严格而且最清晰的闭环可写成四个阶段。

**Stage A：单视图同心初始化。**  
先对内外边界做 GH 二维椭圆拟合与 dual/covariance 传播，得到 \(\operatorname{vec5}(E^*_{j,\mathrm{out}})\)、\(\operatorname{vec5}(E^*_{j,\mathrm{in}})\) 及其协方差；再用 Wang 的 conic pencil 特征值方法恢复真实投影圆心 \(p_j\) 与半径比一致性，用 Huang 的 common self-polar triangle 恢复 \(l_{\infty,j}\)，从而给出 \(n_j^{(0)}\) 与结构化 \(H_j^{(0)}\)。Stage A 的本质不是最终求圆心，而是**稳定法向与单应结构的 basin selection**。 [P1; P7; P8; U2, §4–§6; U3, §11]

**Stage B：exact GH 的 conic-space 联合阶段。**  
以 \((C,n)\) 或 \((C,N_{\mathrm{out}})\) 为 target block，以相机位姿为 camera block，把每个 image–target 的内外边界作为双分支 GH 因子，使用
\[
F_{j,k}(C,n,S_j,M_j,E^*_{j,k,\mathrm{obs}})=0
\]
并采用 exact local weight
\[
W_{ij}=(B_{ij}\Sigma_{l_{ij}l_{ij}}B_{ij}^T)^{-1}.
\]
若内外边界相关可得，则用 10 维联合因子；否则承认是近似分支化。Stage B 的作用是：把 2D 椭圆不确定度、相机位姿先验与 3D 同心约束统一在 exact GH 中，并把尺度（已知半径）与多视几何耦合起来。 [P1, Eq. (28)–(35); P2, Eq. (14)–(21); U1, §9–§10; U2, §6]

**Stage C：几何 refinement 阶段。**  
取 Stage B 输出的 \(n^{(0)}\) 作为硬固定或软锚定，转入 contour-space 几何目标
\[
\min_{\theta} J_{\mathrm{geo}}(\theta)
\quad\text{或}\quad
\min_{\theta} J_{\mathrm{geo}}(\theta)+\lambda_n\|n-n^{(0)}\|_{W_n}^2,
\]
只允许
\[
\theta_{\mathrm{free}}=
(C,\{\Delta t_j\},\eta)
\]
继续优化。这里 \(\eta\) 只容纳确有物理动机的 nuisance，如反光内圈的有效半径偏置或残余畸变补偿。Stage C 的目标非常明确：**在不破坏 normal gain 的前提下，把圆心、平移与必要偏置交给真正的几何残差来解释。** [P10; P11; P12; P14; U3, §5–§11]

**Stage D：稀疏求解与协方差恢复。**  
把共享相机状态都提升为参数块并附加高斯先验，完成 GH 观测消元，再按 camera–target 二部图组装块稀疏 Hessian；若目标数多于相机数，则优先对 target blocks 做 Schur 消元得到 reduced camera system；反之亦可交换消元顺序。最后在 datum 明确后恢复所需对角块或边缘协方差，而不是盲目求整个逆矩阵。Stage D 不是“另起炉灶”，而是 Stage B/C 的线性代数后端。 [P3; P4; U1, §5–§7]

## 9. 作为 Python 库的推荐框架（只讨论架构，不给实现代码）

### 9.1 总体原则

库不应把“代数残差”和“投影几何残差”混成一个模糊的大模块，而应明确分成两条残差链：  
(1) **conic-space / exact GH 链**：负责不确定度一致、全局联合、稀疏化友好；  
(2) **contour-space / geometric refinement 链**：负责显式 eccentricity 感知下的圆心与平移修正。  
这两条链共享同一套几何原语、相机状态与约束对象，但 solver/back-end 应分离。这个分离正好对应 [U1] 的 exact GH 稀疏化主线与 [U3] 的“法向先稳、圆心后几何”的主线。 [U1][U3]

### 9.2 推荐目录结构

一个理性的 Python 包结构可以写成：

```text
ghall/
  geometry/
    conic.py              # Conic2D, DualConic2D, plane conic transforms
    circle3d.py           # Circle3DState(C, n, radii) / TargetPlaneState
    camera.py             # CameraState(K, R, t) and priors
    homography.py         # H_j initialization from p_j, l_inf,j and conics
  front/
    ellipse_gh.py         # 2D GH ellipse fit, covariance output
    dualize.py            # E -> E* and covariance propagation
    concentric_init.py    # Wang/Huang/Hao based p_j, l_inf,j, n_j^(0), H_j^(0)
  factors/
    gh_conic_factor.py    # returns A_i, B_i, Sigma_i, c_i
    contour_factor.py     # point-to-curve geometric residuals
    priors.py             # camera priors, normal anchor, nuisance priors
    constraints.py        # shared-center, coplanar, concentric, datum
  reducers/
    exact_gh.py           # local elimination: W_i=(B_i Sigma_i B_i^T)^(-1)
    approximate_gh.py     # optional CASE-B/CASE-D style approximations
  sparse/
    blocks.py             # U/E/C assembly
    schur.py              # explicit/implicit Schur, covariance blocks
    pcg.py                # preconditioned CG
    cholmod.py            # sparse Cholesky adapter
    gauge.py              # datum/gauge manager
  pipelinesengine/
    init.py
    exact_gh.py
    geom_refine.py
    covariance.py
  configs/
    residual_modes.py     # "gh_conic", "sampson", "contour_odr"
```

这里最核心的架构决策是：`factors/gh_conic_factor.py` **不要**直接返回普通最小二乘残差，而应返回 \((A_i,B_i,\Sigma_i,c_i)\) 这样 exact GH 所需的局部对象；`reducers/exact_gh.py` 再把它们消元成显式块二次项。这样 exact GH 与 approximate GM-like back-end 才能共存，而且不会把统计模型混淆。 [P2; U1, §1–§3]

### 9.3 “代数残差架构” 与 “投影几何残差架构” 应如何分开

**A. 代数残差 / exact GH 架构。**  
该架构的基本单元是**局部观测模型**，接口不是 `residual(x)`，而是  
`linearize(state) -> (A_i, B_i, Sigma_i, c_i, meta)`。  
随后由 `ExactGHReducer` 统一计算
\[
W_i=(B_i\Sigma_iB_i^T)^{-1},
\quad
H_i=J_i^TW_iJ_i,
\quad
b_i=J_i^TW_i c_i.
\]
这样做的优点是：你可以在不改 factor 代码的情况下切换 exact GH 与近似 GH；缺点是因子层更“测量学”而不那么像普通 BA。对于需要严格保留 conic covariance、inner/outer correlation 与 pose prior 的阶段，这条链是唯一正确的架构。 [P1; P2; U1]

**B. 投影几何残差架构。**  
该架构的基本单元是**forward projector + nearest-point / AML evaluator**，接口更像  
`evaluate(state, observations) -> residuals, jacobians`。  
其中 `state` 只包含自由变量 \((C,\{\Delta t_j\},\eta)\) 或其带锚定版本，`observations` 是 contour points 或局部 conic samples。此处应允许三种 mode：`contour_odr`（最终阶段）、`sampson`（桥接阶段）、`algebraic_point_conic`（仅做初始化/调试）。这样分层后，“几何 refinement 为什么只放开圆心和平移”会自然体现在 state design 中，而不会依赖散落在代码里的 if-else。 [P11; P14; P17; P18; U3]

### 9.4 对 sparse solver 的接口建议

`sparse/blocks.py` 不应关心 residual family，只关心最终的块二次项。因此它的输入最好是统一的 `BlockFactor`：
\[
\phi_i(\Delta x_i)=\frac12(c_i-J_i\Delta x_i)^T W_i (c_i-J_i\Delta x_i),
\]
输出是相机块、target 块与耦合块：
\[
U,\ E,\ C,\ b_y,\ b_z .
\]
这样，无论 \(J_i\) 来自 exact GH 消元后的 conic factor，还是来自 contour-space geometric factor，后端都能复用同一套 Schur/PCG/Cholesky 逻辑。换言之，**稀疏后端只接受 block-quadratic abstraction，不直接依赖具体观测形式。** [P4, Eq. (7)–(12); U1, §5–§6]

`gauge.py` 应被视为一等公民，而不是后处理脚本。它至少要提供三种 datum 策略：  
(1) 固定一相机位姿；  
(2) 固定一 target 平面坐标系；  
(3) 将相机/target 先验解释为 gauge-breaking priors。  
原因很简单：一旦省略这个模块，`schur.py` 与 `cholmod.py` 必然会在某些数据集上遇到奇异或近奇异系统，而用户会误以为是“数值实现不好”，实际上问题来自 gauge deficiency。 [P3, §9; U1, §7]

### 9.5 推荐的两阶段运行方式

从工程与理论同时兼顾的角度，库最适合暴露两条顶层 pipeline：  

1. `solve_exact_gh_conic_bundle(...)`  
   输入双 conic observations、pose priors、可选 inner/outer cross-covariance，输出 \((\hat C,\hat n,\hat{\text{poses}})\) 及协方差。该 pipeline 追求统计一致性与可扩展稀疏解。 [P1; P2; U1; U2]

2. `refine_center_with_projective_geometry(...)`  
   以前一阶段的 \(\hat n\) 为 hard fix 或 soft anchor，输入 contour points / conic samples，输出更新后的 \(\hat C\)、\(\hat t_j\) 与必要 nuisance。该 pipeline 追求圆心与平移的几何无偏 refinement。 [P10; P11; P12; P14; U3]

两条 pipeline 不应互相覆盖；正确关系是**Stage-B 为 Stage-C 提供 basin 与 normal anchor，Stage-C 为 Stage-B 提供 center-sensitive 后处理**。这正是你当前任务中“同心约束先把法向做稳，再把圆心交给几何残差”的最理性库化方式。 [U1][U2][U3]

## 10. 结论

对你当前要完成的工作，严格理论上最合理的方案不是“在代数残差和几何残差之间二选一”，而是把它们按功能拆开并串成闭环：

1. **用同心圆投影约束得到稳定法向与初始单应结构。**  
   单视图层面，Wang 的 conic pencil 可恢复真实投影圆心与半径比，Huang 的 common self-polar triangle 可同时恢复圆心与支撑平面无穷远线；再由 \(n_j\sim K_j^T l_{\infty,j}\) 得到稳定法向初值。 [P7; P8; P5; U2; U3]

2. **构建 world circle \(\rightarrow\) image conic/contour 的投影几何残差。**  
   conic-space 层面采用 GH(2014) 的 dual quadric / dual conic 模型；contour-space 层面采用 point-to-projected-curve 的几何距离。前者适合 exact GH 联合与不确定度传播，后者适合圆心 refinement。 [P1; P11; P15; U2; U3]

3. **用共享圆心、共面、同心作为硬约束或参数化内生约束。**  
   用 \((C,n)\) 或 plane-chart 统一表示双圆，可把“共享圆心 + 共面 + 已知半径”全部装进 forward model，而不是靠事后软惩罚维持。 [P1; P5; U2]

4. **在几何阶段把法向固定或轻度锚定，只允许圆心、平移及必要 nuisance 继续优化。**  
   这是因为同心约束主要稳的是法向/结构，而圆心主要受 eccentricity 与几何残差控制；若法向再次完全放开，Stage-A 的收益会被回吐。 [P9; P10; P11; P12; U3]

5. **稀疏求解必须以 exact GH 的观测消元和 Schur 稀疏结构为基础。**  
   大规模时，必须先做 \(W_i=(B_i\Sigma_i B_i^T)^{-1}\) 的 local GH reduction，再把共享观测提升为参数先验，然后在块稀疏 Hessian 上做 Schur/PCG/Cholesky；否则“GH 大规模化”只会停留在口号。 [P2; P3; P4; U1]

换句话说，最推荐的理论与库化主线不是“彻底抛弃 GH 改做普通 BA”，也不是“继续靠纯代数残差硬顶圆心”，而是：

\[
\text{同心投影约束稳定法向与单应初始化}
\;\Longrightarrow\;
\text{exact GH conic bundle 做全局联合}
\;\Longrightarrow\;
\text{法向固定/锚定下的 contour-space 几何 refinement}
\;\Longrightarrow\;
\text{Schur/PCG/协方差恢复}.
\]

这条路线既完整吸收了你给的三份笔记的主张，也与原始文献的统计与几何理论保持一致。 [U1][U2][U3]

---

## 参考文献（原始文献）

[P1] B. Soheilian and M. Brédif, “Multi-view 3D Circular Target Reconstruction with Uncertainty Analysis,” *ISPRS Annals of the Photogrammetry, Remote Sensing and Spatial Information Sciences*, II-3, pp. 143–148, 2014. DOI: 10.5194/isprsannals-II-3-143-2014.

[P2] J. Schneider, C. Stachniss, and W. Förstner, “On the Quality and Efficiency of Approximate Solutions to Bundle Adjustment with Epipolar and Trifocal Constraints,” *ISPRS Annals of the Photogrammetry, Remote Sensing and Spatial Information Sciences*, IV-2/W3, pp. 81–88, 2017. DOI: 10.5194/isprs-annals-IV-2-W3-81-2017.

[P3] B. Triggs, P. F. McLauchlan, R. I. Hartley, and A. W. Fitzgibbon, “Bundle Adjustment — A Modern Synthesis,” in *Vision Algorithms: Theory and Practice*, LNCS 1883, pp. 298–372, 2000. DOI: 10.1007/3-540-44480-7_21.

[P4] S. Agarwal, N. Snavely, S. M. Seitz, and R. Szeliski, “Bundle Adjustment in the Large,” in *ECCV 2010*, LNCS 6312, pp. 29–42, 2010. DOI: 10.1007/978-3-642-15552-9_3.

[P5] R. Hartley and A. Zisserman, *Multiple View Geometry in Computer Vision*, 2nd ed., Cambridge University Press, 2004.

[P6] J.-S. Kim, P. Gurdjos, and I.-S. Kweon, “Geometric and Algebraic Constraints of Projected Concentric Circles and Their Applications to Camera Calibration,” *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 27(4), pp. 637–642, 2005. DOI: 10.1109/TPAMI.2005.80.

[P7] H. Huang, H. Zhang, and Y.-m. Cheung, “The Common Self-polar Triangle of Concentric Circles and Its Application to Camera Calibration,” in *CVPR 2015*, pp. 4065–4072, 2015. Open access: CVF proceedings.

[P8] X. Wang, A. Chern, and M. Alexa, “Center of Circle after Perspective Transformation,” arXiv:1902.04541, 2019.

[P9] F. Hao, J. Su, J. Shi, C. Zhu, J. Song, and Y. Hu, “Conic tangents based high precision extraction method of concentric circle centers and its application in camera parameters calibration,” *Scientific Reports*, 11, 20686, 2021. DOI: 10.1038/s41598-021-00300-y.

[P10] F. Liebold and H.-G. Maas, “Eccentricity Correction Methods for Circular Targets in Perspective Projection,” *ISPRS Archives*, XLVIII-2/W7-2024, pp. 65–72, 2024. DOI: 10.5194/isprs-archives-XLVIII-2-W7-2024-65-2024.

[P11] S. J. Ahn, W. Rauh, and H.-J. Warnecke, “Least-squares orthogonal distances fitting of circle, sphere, ellipse, hyperbola, and parabola,” *Pattern Recognition*, 34(12), pp. 2283–2303, 2001. DOI: 10.1016/S0031-3203(00)00152-7.

[P12] A. A. Al-Sharadqah and D. K. C. Ho, “Solutions and evaluations for fitting of concentric circles,” *Signal Processing*, 120, pp. 468–479, 2016. DOI: 10.1016/j.sigpro.2015.09.025.

[P13] G. H. Golub and V. Pereyra, “The differentiation of pseudo-inverses and nonlinear least squares problems whose variables separate,” *SIAM Journal on Numerical Analysis*, 10(2), pp. 413–432, 1973. DOI: 10.1137/0710036.

[P14] D. P. O’Leary and B. W. Rust, “Variable projection for nonlinear least squares problems,” *Computational Optimization and Applications*, 54(3), pp. 579–593, 2013. DOI: 10.1007/s10589-012-9492-9.

[P15] L. Yang, F. Zhou, W. Zhang, and Y. Liu, “A novel camera calibration method based on circle projection model,” *Measurement*, 222, 113651, 2023. DOI: 10.1016/j.measurement.2023.113651.

[P16] A. W. Fitzgibbon, M. Pilu, and R. B. Fisher, “Direct least squares fitting of ellipses,” *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 21(5), pp. 476–480, 1999. DOI: 10.1109/34.765658.

[P17] P. D. Sampson, “Fitting conic sections to ‘very scattered’ data: An iterative refinement of the Bookstein algorithm,” *Computer Graphics and Image Processing*, 18(1), pp. 97–108, 1982.

[P18] Z. L. Szpak, W. Chojnacki, and A. van den Hengel, “Guaranteed Ellipse Fitting with the Sampson Distance,” in *ECCV 2012*, LNCS 7576, pp. 87–100, 2012. DOI: 10.1007/978-3-642-33715-4_7.

---

## 参考文献（你提供的笔记，作为二级出处）

[U1] `gh-large-scale.md`：**GH 大规模化的严格理论：从 Gauss–Helmert 观测消元到 Schur 补与几何稀疏性**。  
[U2] `gh-improve.md`：**基于已知内外径圆环靶标的多视图联合 Gauss–Helmert 圆重建与不确定度传播：从 GH(2014) 单圆模型到同心双圆模型的纯理论闭环改造**。  
[U3] `gh-dual-joint-optim.md`：**GH Dual Joint Optimization：在稳定法向改进下继续改善圆心误差的理论方案**。
