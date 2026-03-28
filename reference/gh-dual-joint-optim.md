# GH Dual Joint Optimization：在稳定法向改进下继续改善圆心误差的理论方案

## 1. 问题背景与本文结论

你当前观察到的现象是：**同心圆环（或双圆）约束已经能在多数情形下显著改善单圆基线的法向误差，但圆心误差没有同步改善**。这一现象从理论上并不反常。文献表明，**法向/姿态**与**圆心/位置**在圆特征成像中并不是由同一类信息主导的：  
- 法向更强地受圆在图像中的**形状信息**（长短轴、圆点/无穷远线、投影几何结构）控制；  
- 圆心更强地受**偏心误差（eccentricity）**、中心代理量的选择、以及最终代价函数是否真正对应几何误差所控制。  

因此，**“同心约束已经把法向稳定下来”并不自动推出“圆心也会变好”**。真正合理的理论组织方式不是在“代数误差”和“几何误差”之间二选一，而是：

> **代数约束负责稳定法向、确定正确的投影/单应几何结构；几何误差负责驱动圆心收敛到真实的几何位置；偏心误差必须在观测端或模型端被显式处理。**

基于现有文献，本文给出的闭合理论建议是：

1. **保留同心圆环的代数/投影约束**，因为它们对法向和整体几何结构是有利的；  
2. **把圆心的最终估计切换到几何误差主导的联合优化**，而不是继续依赖代数残差作为最终目标；  
3. **不要把椭圆中心直接当作圆心投影**；若当前 pipeline 仍在使用这种代理量，则必须加入**偏心修正**；  
4. 在联合优化中，把**法向视为被代数阶段稳定过的“结构变量”**，把**圆心视为需要由几何误差进一步修正的“位置变量”**；  
5. 采用**共享圆心的同心圆正交距离回归（ODR/MLE）**、**变量投影（variable projection）**和**加权几何残差**，可在不破坏法向收益的情况下更有效地改善圆心误差。

下文按这一逻辑展开。

---

## 2. 为什么“法向改善”不等于“圆心改善”

### 2.1 同心圆投影约束天然更擅长稳定平面法向/投影结构

Kim, Gurdjos 和 Kweon 证明了：**两个同心圆的投影满足额外的几何与代数约束**，这些约束可以显著简化平面仿射结构与欧氏结构的恢复 [1]。  
从广义单应 / 平面重建的角度看，这类约束首先强化的是：

- 投影圆锥曲线之间的耦合关系；
- 平面无穷远线、圆点（circular points）等与法向强相关的结构；
- 同一平面上多圆的一致性。

这意味着：**同心约束首先改善的是“平面姿态/法向所依赖的那部分几何”**。  
它当然也会间接影响中心定位，但这种影响未必足以消除圆心估计中的系统偏差。

### 2.2 文献已指出：单圆姿态精度更依赖椭圆“形状信息”而非中心位置

Wang, Chen 和 Gong 在单圆特征姿态误差分析中明确指出：实验表明，**椭圆的形状信息（长轴、短轴）对姿态恢复精度的影响远大于椭圆中心位置与倾角信息** [2]。  
这条结论非常关键，因为它直接解释了你的现象：

- 当你引入同心圆环约束时，你主要是在增强**形状一致性、投影几何一致性、解的可辨识性**；
- 这些因素首先改善的是**法向误差**；
- 但圆心误差并不必然随着这些量一起下降，因为圆心还受另一类更“位置化”的误差机制支配。

换言之，**法向与圆心在误差传播链路里并不对称**。  
所以“法向已经明显变好，但圆心没怎么变”是有理论基础的。

### 2.3 圆心误差的核心障碍：透视下椭圆中心并不是真实圆心投影

这是理解问题的最关键一环。  
Liebold 和 Maas 对 circular target 的透视偏心现象作了非常直接的概括：在透视投影下，**图像上测得的椭圆中心一般不等于空间圆心的真实投影点**，这一差异称为 **eccentricity**，会带来系统误差 [3]。

Hao 等在 concentric circles 的中心提取研究中，把这一点写得更具体：  
若空间圆经平面单应投影为图像椭圆，则图像椭圆中心 \((x_{ec},y_{ec})\) 可写成 [4]

\[
x_{ec}=\frac{C+r^{2}D}{A+r^{2}B},\qquad
y_{ec}=\frac{E+r^{2}F}{A+r^{2}B},
\]

其中 \(r\) 为原始圆半径，\(A,B,C,D,E,F\) 由单应变换决定。  
这一 published formula 的直接含义是：

1. **图像椭圆中心依赖于圆半径 \(r\)**；  
2. 因而即便空间中两圆同心，它们投影后的**两条椭圆的中心一般也不重合**；  
3. 真实的“空间圆心投影”是另一个几何点，而**不是椭圆拟合返回的中心**；  
4. 所以，如果联合优化仍把“椭圆中心”当作“圆心投影”的代理量，**圆心误差会残留系统偏差**，哪怕法向已经因同心约束而变好。

这正是为什么**“仅靠同心约束改进法向”**和**“真正改进圆心”**是两件不同的事。

---

## 3. 为什么最终必须让圆心由几何误差主导，而不是由代数误差主导

### 3.1 代数拟合适合初始化，但不天然等价于圆心几何精度最优

Ahn, Rauh 和 Warnecke 系统讨论了圆、椭圆等二次曲线的**正交距离最小二乘拟合**，其核心思想是直接最小化点到几何曲线的正交距离，而不是最小化代数方程值 [5]。  
Chernov 和 Lesort 则分析了圆拟合问题，指出尤其在短弧等困难情形下，圆拟合会出现明显的不稳定性，必须谨慎选择最终优化准则 [6]。  
随后，Al‑Sharadqah 与 Chernov 又通过高阶误差分析说明：**不同拟合准则之间的差别恰恰体现在高阶偏差项上**，这会直接影响中心与半径估计 [7,8]。

这些工作共同说明一件事：

> **代数误差是很好的计算代理和初始化工具，但它不是圆心几何精度的天然最终准则。**

### 3.2 对同心圆而言，几何误差在统计意义上是正统目标

对你的问题尤其重要的是 Al‑Sharadqah 与 Ho 关于**同心圆拟合**的结果。  
他们证明：在**同方差、各向同性观测噪声**假设下，**同心圆的最大似然估计（MLE）等价于正交距离回归（ODR）**；同时，这类方法在统计上可达到 Kanatani–Cramér–Rao lower bound（KCR 下界）[9]。  
Ma 与 Ho 对 coupled circles / ellipses 的研究也给出了一致方向：对于耦合几何对象，应该采用**渐近有效（asymptotically efficient）**的估计，而不是只停留在直接代数拟合 [10]。

因此，从纯理论上说：

- **代数约束**负责给你一个稳定、落在正确 basin 内的初值；
- **几何误差 / ODR / MLE**才是圆心最终应该服从的目标函数。

这并不是“把代数误差全部抛弃”，而是把它放回它真正适合的位置：  
**用于初始化、约束、正则化，而不是作为圆心最终估计的唯一依据。**

---

## 4. 代数约束与几何误差的正确结合方式：不是二选一，而是“约束 + 目标”的分工

很多实现会把“代数误差”和“几何误差”理解成两个互斥的目标函数，然后直接做一个随意加权的线性组合。  
这在理论上往往并不理想，原因有二：

1. **代数残差的量纲与尺度归一化方式依赖参数化**，不同 conic normalization 下权重难以解释；  
2. 圆心误差需要的是对**真实几何偏差**敏感的目标，而不是继续对 conic 系数做代理优化。

更合理的做法是：

- **把同心圆的代数/投影约束当成约束集合或初始化来源**；
- **把几何误差当成最终优化目标**。

这类思想与 constrained fitting、coupled objects fitting 的经典路线是一致的 [11,12]。  
也就是说，所谓“有机结合”，最自然的方式不是“随便把两个 cost 相加”，而是：

> **用代数理论定义可行域/初值/结构锚点，用几何理论定义最终代价。**

---

## 5. 建议的理论框架：GH Dual Joint Optimization

下面给出一个与当前问题最匹配的闭合理论框架。  
它并不要求你放弃已有的同心圆环约束，相反，它把这些约束保留下来，但重新分配它们的职责。

### 5.1 参数分块：把“结构变量”和“位置变量”分开看

令参数向量写为

\[
\theta = (\theta_n,\theta_c,\theta_r),
\]

其中：

- \(\theta_n\)：与**法向 / 平面单应 / 圆点 / 无穷远线**等相关的结构变量；
- \(\theta_c\)：与**圆心 / 平面内位置 / 平移**等相关的中心变量；
- \(\theta_r\)：各个圆的半径或其他 nuisance 参数。

你当前同心约束已经说明：\(\theta_n\) 的估计已经得到明显改善。  
那么后续理论的重点就应转为：**在尽量不扰动 \(\theta_n\) 的前提下，让 \(\theta_c\) 由几何误差继续下降。**

### 5.2 第一阶段：代数 / 投影约束阶段——专门服务于法向与可行域

第一阶段保留你现有的同心圆环约束与投影结构约束。  
其理论依据来自：

- projected concentric circles 的几何与代数约束 [1]；
- coupled geometric objects 的直接/最小二乘拟合 [11]；
- concentric circles 的直接代数与数值拟合方法 [9,10]。

第一阶段的目标不再理解为“直接得到最优圆心”，而是：

1. 求得一个**法向稳定**的解 \(\hat\theta_n^{(0)}\)；
2. 得到一个几何上自洽的初值 \(\hat\theta_c^{(0)}\)；
3. 限定第二阶段搜索的可行域。

这一步本质上是**结构稳定器（structure stabilizer）**。

### 5.3 第二阶段：几何误差阶段——专门服务于圆心修正

如果你掌握的是每条圆环的轮廓点 \(x_{ij}\)，则对第 \(i\) 个圆可采用标准的正交距离形式 [5,9]：

\[
J_{\mathrm{geo}}(c,\{R_i\})=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
w_{ij}\bigl(\|x_{ij}-c\|-R_i\bigr)^2.
\]

这里：

- \(c\) 是共享圆心；
- \(R_i\) 是第 \(i\) 个圆的半径；
- \(w_{ij}\) 是权重，稍后讨论；
- 残差 \(\|x_{ij}-c\|-R_i\) 就是观测点到相应圆的**正交距离（带符号距离）**。

对 concentric circles，在同方差、各向同性噪声下，上式对应的最小化与 MLE 等价 [9]。  
因此，这一步对圆心的意义是非常明确的：它是在**直接最小化圆心的几何误差来源**。

如果你不是在“像平面圆”层面优化，而是在“世界圆经过投影后形成的图像曲线”层面优化，那么更一般的目标可写为：

\[
J_{\mathrm{proj}}(\theta)=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
w_{ij}\,d^2\!\bigl(x_{ij},\mathcal E_i(\theta)\bigr),
\]

其中 \(\mathcal E_i(\theta)\) 是参数 \(\theta\) 下第 \(i\) 个世界圆投影到图像上的预测曲线，  
\(d(x_{ij},\mathcal E_i(\theta))\) 表示观测点到该预测曲线的欧氏距离。  

这就是更一般的**投影几何误差**。  
其思想与 circle projection model 一类方法是一致的：最终应该最小化的是**观测轮廓到预测投影曲线的距离**，而不是中心代理量或代数方程值 [4,13]。

### 5.4 “有机结合”的标准形式：几何目标 + 代数约束，而不是纯代数终结

因此，更合适的联合问题应写成

\[
\min_{\theta} J_{\mathrm{proj}}(\theta)
\quad
\text{s.t.}\quad
\Psi_{\mathrm{conc}}(\theta)=0,
\]

其中 \(\Psi_{\mathrm{conc}}(\theta)=0\) 表示同心、共面、投影一致性等由第一阶段和已知几何结构定义的约束。  
这正是“**代数理论定义约束，几何理论定义目标**”的形式。

若在实现上精确硬约束较困难，则标准的 practical relaxation 是

\[
\min_{\theta}
J_{\mathrm{proj}}(\theta)
+
\lambda\,
\|\mathcal N(\theta)-\mathcal N(\hat\theta_n^{(0)})\|_{W_n}^{2},
\]

其中 \(\mathcal N(\theta)\) 提取法向相关变量，\(\hat\theta_n^{(0)}\) 是第一阶段得到的法向初值。  
它的含义是：

- 第二阶段允许圆心继续动；
- 但法向不再“自由漂移”，而是被第一阶段已经得到的可靠法向轻度锚定。

这种 **constrained / regularized nonlinear least squares** 思想与耦合几何对象拟合、受约束几何拟合的经典路线一致 [11,12]。  
对你的问题而言，这一步的目的非常明确：**保住法向收益，同时把圆心交给几何误差来改进。**

---

## 6. 用变量投影专门增强圆心可辨识性

如果几何目标采用的是同心圆正交距离形式，那么半径 \(R_i\) 对圆心 \(c\) 来说是典型的 nuisance 参数。  
这时可以利用 separable nonlinear least squares / variable projection 的思想 [14,15]：

对固定 \(c\)，令

\[
J_{\mathrm{geo}}(c,\{R_i\})=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
w_{ij}(\|x_{ij}-c\|-R_i)^2.
\]

对每个 \(R_i\) 求偏导并令其为零，可得最优半径的闭式解

\[
R_i^{\star}(c)=
\frac{\sum_{j=1}^{n_i} w_{ij}\|x_{ij}-c\|}
{\sum_{j=1}^{n_i} w_{ij}}.
\]

把它代回去，可得到只关于中心的 reduced objective：

\[
J_{\mathrm{red}}(c)=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
w_{ij}
\Bigl(\|x_{ij}-c\|-R_i^{\star}(c)\Bigr)^2.
\]

这个 reduced problem 的重要意义是：

1. **把半径这一组 nuisance 参数消去**，减少优化维数；  
2. 让优化更直接地围绕共享圆心进行；  
3. 在法向已经由第一阶段稳定后，第二阶段就更像一个“圆心专用 refinement”。

Golub–Pereyra 的 variable projection 及其后续现代实现都表明：对可分离的非线性最小二乘问题，这种消元通常会带来**更好的数值条件与更强的全局收敛倾向** [14,15]。  
所以，如果你的圆心始终不改善，一个很可能的原因是：**当前几何 refinement 还没有把“共享圆心”真正做成 reduced variable，而是让它和其他 nuisance 参数彼此稀释了。**

---

## 7. 真正决定圆心能否变好的关键：显式处理 eccentricity

### 7.1 只要仍然把椭圆中心当圆心代理，圆心误差就会留有系统偏差

前文已经说明，透视下椭圆中心并不等于真实圆心投影 [3,4]。  
因此，只要几何阶段仍然主要围绕以下观测量构造：

- inner ellipse center；
- outer ellipse center；
- 或某种由 conic coefficients 直接算出的“椭圆中心代理”；

那么圆心误差一般就不可能被完全消掉。  
这不是优化器不够强，而是**观测模型本身有偏**。

### 7.2 观测端修正：先把“真实圆心投影”从同心几何中恢复出来

这一类方法的共同思想是：  
不要直接把椭圆拟合中心作为 feature point，而是利用同心圆投影的额外几何性质恢复真实的中心投影。相关路线包括：

- 基于 **cross-ratio** 与 **pole–polar** 的同心圆中心定位 [16]；
- 不依赖先验半径的 concentric center location 改进法 [17]；
- 基于 **tangent lines** 的 concentric center 提取 [4]；
- 基于 **common self-polar triangle** 的 projected center 检测 [18]；
- 系统性的 observation-side / model-side eccentricity correction [3]。

这一路线适合于以下情况：  
你当前 pipeline 只能方便地接收“图像中心点”类型的中间量，而不能轻易切换到轮廓级别优化。  
那么最少也应该把原来的“椭圆中心观测”替换成“**经过偏心修正后的圆心投影观测**”。

### 7.3 模型端修正：从根上避免把椭圆中心当成优化变量

从理论上更彻底的方案，是 Yang 等提出的 **circle projection model** 路线 [13]：  
不再依赖 circle center / ellipse center 的显式对应，而是**直接建立世界圆方程到图像椭圆方程的映射，并通过非线性优化求解参数**。  
这类方法的优势是：

- 残差定义在**投影曲线本身**，不是定义在中心代理点上；
- 因而 eccentricity 不再是“后补的校正项”，而是在 forward model 中被自然吸收；
- 圆心成为由整体投影几何隐式确定的量，而不是一个带偏观测量。

对你当前“法向已稳、圆心不动”的问题，这其实是最符合机理的答案：

> **如果法向阶段已经主要受益于同心投影约束，那么圆心阶段就不该再继续优化 conic 系数或椭圆中心，而应直接优化世界圆到图像曲线的几何投影误差。**

---

## 8. 为什么加权几何误差对圆心比对法向更重要

### 8.1 异方差/相关噪声会首先体现在圆心偏差上

在很多真实图像中，轮廓点噪声并不是独立同分布的：  
不同边缘方向、不同局部曲率、不同对比度下，提取误差往往表现为异方差，甚至会有相关性。  
Chernov 与 Sapirstein 专门研究了**带相关噪声的圆拟合**，表明 MLE/几何拟合需要显式考虑噪声协方差 [19]。  
Yin 与 Wang 则研究了**异方差回归模型下的圆参数估计**，给出两阶段估计在均方误差上优于普通最小二乘的结果 [20]。

这对你的问题的启示是：

- 法向更多由全局形状/投影结构约束决定，因此对某些局部异方差会相对鲁棒；  
- 圆心是典型的位置变量，更容易被局部提取噪声“拉偏”；  
- 所以几何阶段最好采用**加权几何误差**，必要时用协方差加权，而不是默认所有轮廓点贡献完全相同。

### 8.2 建议的权重形式

若用标量正交距离，可采用

\[
J_{\mathrm{wgeo}}=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
w_{ij}\,d_{ij}^{2},
\qquad
d_{ij}=\|x_{ij}-c\|-R_i.
\]

若采用 2D 向量形式的投影残差 \(\mathbf r_{ij}\)，则可用标准协方差加权

\[
J_{\Sigma}=
\sum_{i=1}^{m}\sum_{j=1}^{n_i}
\mathbf r_{ij}^{\top}\Sigma_{ij}^{-1}\mathbf r_{ij}.
\]

这里并没有引入任何新的、文献中不存在的几何；  
它只是把几何拟合从“均匀噪声”推广到“带权 / 带协方差”的标准统计建模 [19,20]。  
对于圆心估计，这一步通常比对法向更敏感、更值得做。

---

## 9. 如果担心从代数直接切换到 ODR 太硬，可以使用 Sampson 类一阶几何近似做过渡

在一些 conic fitting 问题中，完全的正交距离优化可能数值上更重，也更依赖初值。  
这时文献中常把 **Sampson distance** 或一阶几何近似作为过渡层 [21–23]。  
但这一层只能理解为：

- 介于纯代数残差与 full geometric error 之间的**近似层**；
- 用来改善从代数初始化到几何最终优化之间的“接缝”。

它**不应该成为最终圆心估计的停留点**。  
Harker 与 O’Leary 甚至专门讨论了 Sampson 类距离与真正几何距离之间的差异 [22]。  
因此，对于你的问题，最合理的使用方式是：

1. 先由同心代数约束得到稳定法向初值；
2. 必要时先跑一个 Sampson / first-order geometric stage；
3. 最终仍落到 ODR / reprojection geometric stage。

也就是说，**Sampson 可以是桥，但不能是终点**。

---

## 10. 本文框架为什么能够“稳住法向，同时改善圆心”

把前面的文献结果串起来，可以得到一个完整的因果链条。

### 10.1 法向已经受益于同心代数/投影结构
这是 [1,2] 直接支持的。  
同心圆的投影约束提升了形状一致性和姿态可辨识性，因此法向本来就会先改善。

### 10.2 圆心之所以没改善，是因为你还没有切换到真正以圆心为中心的几何目标
如果几何阶段仍以 conic coefficient residual、ellipse center residual 或与它们等价的代理量为主，那么圆心只是在被“顺带更新”，而不是被直接优化。  
这解释了“法向变好但圆心不动”。

### 10.3 把中心变量交给 ODR / MLE，会从统计意义上把目标函数对准圆心
[5,9,10] 已经表明，对 circles / concentric circles / coupled objects，几何误差是统计上更正统的最终目标。  
因此第二阶段应该由 ODR / reprojection geometry 接管。

### 10.4 把 eccentricity 明确建模，才能消掉系统偏差
[3,4,13,16–18] 的共同信息是：  
只要仍然把椭圆中心当圆心投影，圆心偏差就不可能真正消失。  
偏心误差必须被显式修正，且最好在模型端解决。

### 10.5 用 variable projection、加权误差和法向锚定，才能做到“只让该动的变量动”
- variable projection 让半径等 nuisance 参数不再稀释圆心更新 [14,15]；
- 加权几何误差减少异方差噪声对圆心的拉偏 [19,20]；
- 法向锚定或约束保证第二阶段不会把第一阶段已经得到的法向收益重新放掉 [11,12]。

因此，这一框架具备你想要的性质：

> **法向由第一阶段同心约束继续维持在低误差区；圆心由第二阶段几何误差继续下降；偏心误差不再作为系统偏差残留。**

---

## 11. 针对当前问题，最推荐的理论路线

如果只保留一个最核心的建议，那么就是：

> **不要把“是否从代数误差切到几何误差”理解为替换整个 pipeline；  
> 正确做法是：保留同心圆环的代数结构用于法向稳定，再把圆心的最终估计切换到“偏心感知的几何/投影误差最小化”。**

更具体地，推荐的理论次序是：

### 路线 A（最推荐）：模型端联合优化
1. 用同心圆投影约束得到稳定法向与初始单应结构；  
2. 构建 world circle \(\rightarrow\) image conic/contour 的投影几何残差；  
3. 用共享圆心、共面、同心作为约束；  
4. 在几何阶段把法向固定或轻度锚定，只允许圆心、平移及必要 nuisance 参数继续优化。  

这一路线理论上最干净，因为它从根上避免了 ellipse center proxy。

### 路线 B：观测端偏心修正 + 几何 refinement
1. 用 cross-ratio / pole–polar / tangent / self-polar triangle 等方法先恢复真实圆心投影；  
2. 再把修正后的中心输入到后续几何 refinement。  

当你暂时无法改写 forward model 时，这是折中但有效的路线。

### 路线 C：代数初始化 \(\rightarrow\) Sampson 过渡 \(\rightarrow\) full ODR
如果 full ODR 对初值敏感，可先用一阶几何近似做过渡，再进入 full geometric stage。  
这一路线的意义主要是数值稳定，而不是理论终点。

---

## 12. 可检验的理论预言

如果本文框架是对的，那么下面这些现象应该在实验上出现：

1. **圆心改善最显著的场景应是视角更倾斜、eccentricity 更强的场景。**  
   这是根据 [3,4,13] 的投影模型作出的直接推论。  

2. **如果几何阶段仍然使用椭圆中心而不是轮廓/投影曲线残差，则圆心误差改善会有限。**  
   因为系统偏差还在。  

3. **如果把法向完全放开而不做任何锚定，圆心也许会进一步下降，但法向可能回退。**  
   因为第二阶段会重新在耦合参数空间里交易误差。  

4. **加入 variable projection 后，圆心优化应更稳定，尤其是多圆情况下。**  
   因为 nuisance radii 被消去后，中心变量更“显性”。  

5. **加入加权几何误差后，圆心误差下降幅度应大于法向误差下降幅度。**  
   因为异方差和相关噪声首先伤害的是位置变量。

这些不是拍脑袋的经验判断，而是由前述文献共同支持的理论推论。

---

## 13. 结论

对于“同心圆环约束已经明显改善法向，但圆心误差几乎没有变好”这一现象，现有文献给出的解释是充分且一致的：

1. **同心约束首先强化的是法向/投影结构，而不是圆心本身** [1,2]；  
2. **椭圆中心并不是真实圆心投影，偏心误差会给圆心带来系统偏差** [3,4,13]；  
3. **圆心最终应由几何误差（ODR / MLE / reprojection error）而不是代数误差主导** [5–10]；  
4. **代数约束最适合承担“初始化 + 可行域 + 法向锚定”的角色**，而不是作为圆心的最终目标函数 [11,12]；  
5. **最合理的有机结合方式是：代数约束定义结构，几何误差定义中心，偏心修正确保中心代理无偏，variable projection 和加权残差改善圆心可辨识性与统计效率** [14–20]。

因此，若你的目标是“**在保持法向稳定改进的同时显著改善圆心误差**”，那么最推荐的理论方案不是继续加强纯代数约束，而是采用下面这条主线：

> **同心圆投影约束稳定法向  
> +  
> 共享圆心的几何/投影误差最小化  
> +  
> 显式 eccentricity 建模（优先模型端，其次观测端）  
> +  
> variable projection 与加权几何残差。**

这条路线与现有文献完全一致，且能从机理上解释为什么它正好针对了你当前遇到的“法向已好、圆心未好”的症结。

---

## 参考文献

[1] Kim, J.-S., Gurdjos, P., & Kweon, I.-S. Geometric and algebraic constraints of projected concentric circles and their applications to camera calibration. *IEEE Transactions on Pattern Analysis and Machine Intelligence*, 27(4), 637–642, 2005. DOI: 10.1109/TPAMI.2005.80.

[2] Wang, Z., Chen, D., & Gong, J. Pose error analysis method based on a single circular feature. *Pattern Recognition*, 129, 108726, 2022. DOI: 10.1016/j.patcog.2022.108726.

[3] Liebold, F., & Maas, H.-G. Eccentricity Correction Methods for Circular Targets in Perspective Projection. *International Archives of the Photogrammetry, Remote Sensing and Spatial Information Sciences*, XLVIII-2/W7-2024, 65–72, 2024. DOI: 10.5194/isprs-archives-XLVIII-2-W7-2024-65-2024.

[4] Hao, F., Su, J., Shi, J., Zhu, C., Song, J., & Hu, Y. Conic tangents based high precision extraction method of concentric circle centers and its application in camera parameters calibration. *Scientific Reports*, 11, 20686, 2021. DOI: 10.1038/s41598-021-00300-y.

[5] Ahn, S. J., Rauh, W., & Warnecke, H.-J. Least-squares orthogonal distances fitting of circle, sphere, ellipse, hyperbola, and parabola. *Pattern Recognition*, 34(12), 2283–2303, 2001. DOI: 10.1016/S0031-3203(00)00152-7.

[6] Chernov, N., & Lesort, C. Least Squares Fitting of Circles. *Journal of Mathematical Imaging and Vision*, 23(3), 239–252, 2005. DOI: 10.1007/s10851-005-0482-8.

[7] Al‑Sharadqah, A., & Chernov, N. Error analysis for circle fitting algorithms. *Electronic Journal of Statistics*, 3, 886–911, 2009. DOI: 10.1214/09-EJS419.

[8] Al‑Sharadqah, A. Further statistical analysis of circle fitting. *Electronic Journal of Statistics*, 8(2), 2741–2778, 2014. DOI: 10.1214/14-EJS971.

[9] Al‑Sharadqah, A., & Ho, C. K. Solutions and evaluations for fitting of concentric circles. *Signal Processing*, 120, 468–479, 2016. DOI: 10.1016/j.sigpro.2015.09.025.

[10] Ma, M.-X., & Ho, C. K. Asymptotically efficient estimators for the fittings of coupled circles and ellipses. *Digital Signal Processing*, 25, 28–40, 2014. DOI: 10.1016/j.dsp.2013.10.022.

[11] O'Leary, P., Harker, M., & Zsombor-Murray, P. J. Direct and least square fitting of coupled geometric objects for metric vision. *IEE Proceedings - Vision, Image and Signal Processing*, 152(6), 687–694, 2005. DOI: 10.1049/ip-vis:20045206.

[12] Benkő, P., Martin, R. R., Kos, G., & Várady, T. Constrained fitting in reverse engineering. *Computer Aided Geometric Design*, 19(3), 173–205, 2002. DOI: 10.1016/S0167-8396(01)00085-1.

[13] Yang, L., Zhou, F., Zhang, W., & Liu, Y. A novel camera calibration method based on circle projection model. *Measurement*, 222, 113651, 2023. DOI: 10.1016/j.measurement.2023.113651.

[14] Golub, G. H., & Pereyra, V. The differentiation of pseudo-inverses and nonlinear least squares problems whose variables separate. *SIAM Journal on Numerical Analysis*, 10(2), 413–432, 1973. DOI: 10.1137/0710036.

[15] O'Leary, D. P., & Rust, B. W. Variable projection for nonlinear least squares problems. *Computational Optimization and Applications*, 54(3), 579–593, 2013. DOI: 10.1007/s10589-012-9492-9.

[16] Chen, X., Hu, Y., Ma, Z., Yu, S., & Chen, Y. The location and identification of concentric circles in automatic camera calibration. *Optics & Laser Technology*, 54, 185–190, 2013. DOI: 10.1016/j.optlastec.2013.05.029.

[17] Yang, S., Liu, M., Yin, S., Guo, Y., Ren, Y., & Zhu, J. An improved method for location of concentric circles in vision measurement. *Measurement*, 100, 243–251, 2017. DOI: 10.1016/j.measurement.2016.12.045.

[18] Bu, L., Huo, H., Liu, X., & Bu, F. Concentric circle grids for camera calibration with considering lens distortion. *Optics and Lasers in Engineering*, 140, 106527, 2021. DOI: 10.1016/j.optlaseng.2020.106527.

[19] Chernov, N., & Sapirstein, C. Fitting circles to data with correlated noise. *Computational Statistics & Data Analysis*, 52(12), 5328–5337, 2008. DOI: 10.1016/j.csda.2008.05.025.

[20] Yin, P., & Wang, Y. Estimating the parameters of a circle by heteroscedastic regression models. *Journal of Statistical Planning and Inference*, 124(2), 439–451, 2004. DOI: 10.1016/S0378-3758(03)00206-4.

[21] Sampson, P. D. Fitting conic sections to “very scattered” data: An iterative refinement of the Bookstein algorithm. *Computer Graphics and Image Processing*, 18(1), 97–108, 1982. DOI: 10.1016/0146-664X(82)90101-0.

[22] Harker, M., & O’Leary, D. P. First Order Geometric Distance (The Myth of Sampsonus). In *Proceedings of the British Machine Vision Conference (BMVC)*, 2006. DOI: 10.5244/C.20.10.

[23] Szpak, Z. L., Chojnacki, W., & van den Hengel, A. Guaranteed ellipse fitting with the Sampson distance. In *Computer Vision – ECCV 2012*, pp. 87–100, 2012. DOI: 10.1007/978-3-642-33715-4_7.
