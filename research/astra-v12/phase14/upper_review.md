# V14 两组 paired_gaps.csv 来源、严格舍入独立复核

本文件只读取既有正式运行CSV、证明日志、后验路线和原源码。不重跑求解程序、不改变原冻结数据。逐行以Decimal高精度解析，不经double传递。

## 1. 48行来源划分

|组|online（正式全局证）|last（后验原参考证）|Price+独立后验证|Joint（严格松弛界，未全局证）|已知最优值|候选两轮均达到|
|---|---:|---:|---:|---:|---:|---:|
|V14 chain 12|6|5|1|0|12|11|
|V14 ordinary 12|1|0|0|11|1|1|
|Tide chain 12|8|4|0|0|12|12|
|Tide ordinary 12|1|0|0|11|1|1|
|合计|16|9|1|22|26|25|

具体行如下（ordinary编号前缀O14- / OT-）：
- V14 online：C14-01,02,03,04,05,12；O14-V1-20。
- V14 last：C14-06,07,09,10,11。
- V14 Price+独立后验证：C14-08，后验冷价解得到更优全局最优值，正式候选两轮均分尚距最优0.00019243497125。此为known=1、achieved=0的唯一行；不能反改正式成绩。
- Tide online：CT-01,02,03,04,05,08,09,12；OT-V1-20。其中CT-03/08已有另一独立原mask审计（price_extra/），仍分类为online，因为正式已证，并不新增最优题计数。
- Tide last：CT-06,07,10,11。
- 两组剩余ordinary V1-01,02,03,05，V2-03,12,13,22，V3-04,15,23 各11题为Joint严格松弛界，非原图最优证。

逐行确认：
1. 使用各组 formal/runs.csv 原60位Decimal分，按状态未正常返回计0、同算法两轮平均，重新算出全部mixed/candidate/v13字段；与paired_gaps全部一致。
2. 每个online行的正式 proofs_reported.csv 确有合法GLOBAL_OPTIMUM，并且所有该行正式global_exact证书的实际路线Decimal60得分恰与paired_gaps的upper（展示最优真值）一致。对于wrapper，同一正式运行可能包含多个内层证书，统计按题而非按日志条目，避免重复计数。
3. 9个last行的后验证书 exact_reference=1、unresolved=0、won=0，且 last.out 与 upper_gaps.csv 指定的原best_file排列逐任务相同；旧参考就是正式合法最佳，不是后验证明另一条未纳入正式协议的新路线。
4. C14-08专门取 post_exact_independent.json 的global_optimal=true及100位Decimal展示分数，现有paired值与其一致。
5. 所有achieved=1行中，等于该最优展示分数的正式输出，其真实整数gain与 J=500000·cost+B·risk_milli 完全相同。因此这些同目标签名可直接给出真实分数相等，不只是60位Decimal近似碰巧相等。

未发现48行来源、known、achieved或两轮成绩字段的归类错误。

## 2. Joint原始第17与18列是不是可直接使用的保守上界？

old/AstraJoint.cpp main2 最后打印20列（0-based）：
- 16：exact::show(lo)，合法见证得分**下端点**，不得用作上界；
- 17：exact::show(plain)，未训练的初始双指派严格松弛得分上端点；
- 18：exact::show(hi)，训练后经整数匹配重新核验的双指派严格松弛得分上端点；
- 19：时间。

核心路径：
    I64 hi=exact::ub(H,out->top+constant), plain=exact::ub(H,head->top+constant);
    exact::ub(H,val)=exponential(H,normalizer,T·(Q−H)+H·val,T·H).hi
其中 T=10^10，H为锚质量。训练中的float/L-BFGS只生成对偶价格候选；Check::verify把价格取为整数重新计算带符号向外取整的弧/位置权值，求整数完美指派并验证对偶。任意合法价格皆给松弛界；λ为非负整数（从平方得到）。阈值和后续forced/rankcuts统计不会改变两指派top。arcBenefit对收益向上取整、风险项为精确整数，charge作数学floor后扣除，credit向上取整，constant成本项向下取整后扣除。故在此前V11双指派数学模型成立的基础上，整数val保持严格上界语义。

### 2.1 指数的严格整数包围

exact::exponential 采用 P=2^59 的定点整数层：
1. 先用长除法取得 P·|a|/(128b) 的floor及ceil，避免二进制浮点缩放误差。未走常数返回分支时 |a|/(128b)<1/2。
2. 24阶Taylor项用 tl向下、th向上递推。负指数的交错项按符号分别把对应上下端扣/加，尾界小于1/P，故整体再向外放1个整数单位。
3. 七次平方复原原指数。每次低端整数floor、高端整数ceil；动态缩放时低端向下、高端向上；超过安全量返回[0,100·T]。数学上真实得分不超过100，所以该截断严格安全。
4. 最后原得分高端为 up(numHi·Perfect,bottom)，其中 Perfect=100·10^10，up是非负整数精确向上除法。
5. exact::show 手工把该 I64 除以10^10、余数补齐十位小数，完全不使用double/long double或流的setprecision(14)决定尾数。比如原值491485944133打印“49.1485944133”，恒等于上端点有理数本身，并无第二次舍入。

因此17/18列都已经是在10^-10得分单位精确**向上包围**的结果。在Decimal直接解析这些原始文本并取min，保守性不丢失。不能把16列误认为上界；也不能先把17/18转float再任意保留小数后宣称严格值。若另作较少位数展示，可用ROUND_CEILING。此前V13记录的同一原始joint_bound_offline binary SHA256 为 39dcb6e849a6f0a956e1b1b749f4d7058d823f30edd9f712c20d1dbe6edffe37，本轮读取现存binary匹配该值。

## 3. 本轮22行ordinary Joint是否实际用了可能不安全的reported上界？

audit_gaps.py 中曾将 upper=min(original Joint, reported_min_upper)；reported来源可能是另一求解器的浮点展示，程序只在低于已知见证时才向上补1e-8。这一规则**一般**不是严格浮点外包证明（不低于已知见证也不代表不低于未知全局最优）。

但是本轮专门逐行查了这22行：所有对应 source upper_gaps.csv 的 reported 均恰为100（V14显示100.0，Tide100），没有任何行取了有问题的浮点reported。paired_gaps中的22个upper与该题所有实际成功 Joint 输出文件第17/18列的Decimal最小值，逐位完全相同。每组9例只运行mu=1，2例另运行mu=14（V1-05、V2-12）。两组共26个原输出文本，长度均为20字段。

因此当前ordinary Joint上界**无需再额外向外扩1e-8**，它们已经是原始整数上端点。一般报告生成器建议未来对reported仅用原始有理端点（例如raw_upper/raw_scale/normalizer严格向上转换），不要沿用“与见证冲突时才补epsilon”的非保守通用逻辑。

## 4. Exact最优行的Decimal展示与gap解释

paired_gaps对known=1的行用独立Decimal高精度评分展示真实最优值（与已证路线绑定），而非机械保留数学上端点。该Decimal最后一位可能按最近舍入略低于真实无理数；不能把这一串60/100位近似数再当作可直接参与严格剪枝的上界端点。若机器消费表需要严格统一上界，应使用来源upper_gaps.csv中已ROUND_CEILING到10^-10的可靠端值或用严格整数区间重新转换；C14-08可由独立证书胜者区间作外包。对报告精确值展示，数学证书本身证明路线全局最优，因此真实gap=0的结论不依赖Decimal末位。

ordinary未知最优行的gap=严格松弛上界减候选两轮实际均分，是“至已知数学上界的剩余差距上限”，不是可实现的真实损失；只有known=1行才可解释为相对已知最优的真实差距。不能把22个ordinary松弛差距简单当作潜在必得分，更不能外推到官方918。两个cohort来源和输入不同，不应跨cohort把绝对总分直接当同数据提分。此复核不重新运行或修改冻结结果。
