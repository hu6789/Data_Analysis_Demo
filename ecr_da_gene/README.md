# ECR-DA Gene 局部推演 · 01 输入契约

解压后进入 ecr_da_gene 目录，运行 python3 run.py validate。只使用 Python 3 标准库。
三张示例表位于 examples/minimal，输入字段见 docs/input_contract.md。
运行 python3 -m unittest discover -s tests -v 复验本批验收。

## 02 M1 观测整理

运行 python3 run.py prepare，终端会打印 observations.json 的路径。也可用
python3 run.py prepare --output runs/demo02/observations.json 指定目的地（再次执行会更新该文件）。
支持与 validate 相同的 --dataset 和 --task 参数。prepare 整理 dataset 的全部表；
task 提供 tick_seconds，allowed_tables 留作该次推演的选表约束。只用一张表时相应调整两个配置。
源行定位与样本信息用于识别同测；每个输出另有唯一 id。窗口输出保留原值与原时间，仅累计产生量派生窗口平均。
已报告速率保留原单位。输入可在各 output 附加对象、统计口径、参照组等元数据。

## 03 M3 转录演算

python3 run.py simulate --observations runs/demo02/observations.json --output runs/demo03/trace.json
读取 examples/minimal/runtime.json。省略 --observations 时使用 prepare 的结果。python3 run.py invert
使用 inverse.json，两个命令均可用 --runtime 替换演算配置。

gene_fraction_demo_v1 仅为单个开放比例的手算示例。实测状态按观测 ID、对象、条件、背景、尺度、时间和路由校验，
在该 tick 直接计算 U。其余 tick 的 M = 上轮 M + A 占位 × 每 tick 净效应系数。
U = baseline + state_weight × M。D 和 R 可以取给定倍数，也可按 1 + slope × 占位计算；
V = U × D，Y = V × R。跨 tick 仅传递 M。参数和占位均由配置给出，尚未用实验拟合。
R 或 D 未知会使相关结果为 null。局部反推按给定 Y、R、D 求 V、U；零除时保留未知，
正输出配零因子会报告矛盾。报告保留输入配置、公式版本、观测 ID 和逐 tick 中间值。

## 04 M2 配对反推

python3 run.py infer --inference examples/minimal/infer_e1.json
或使用 infer_e3.json。--observations 可读取 M1 观测包，--output 可保存配对证据、假设和结果。
每个任务显式选择关系、公式、允许表、条件、重复和窗口。配对缺失或歧义返回 unmatched。
E1 为指定起点占位下的窗口净变化。E3 的 U 是给定窗口内 D/R 恒定时的平均值；
起点状态不证明整个窗口状态恒定。结果仅为单点标定。需使用文献倍数时可在
references.json 中按 ID 登记 parameter、objects、background、source、unit=factor、
value，并将推演参数写为 {"kind":"reported","id":"对应ID"}。本例参考倍数来自任务指定。

## 05 联解与版本回放

joint --runtime examples/minimal/joint.json 联解 Y=U×R×各启用的直接因子。每行的 Y 和 R 为正，U 跨条件共享。
conditions 为同尺度的手工整理输入，active 表示指定水平的因子，空组的直接倍数为 1。约束中的指数作用于对应变量，所有幂的乘积等于 value。
这是确定性等式求解，未实现带噪声数据的统计拟合。record --reports 接受已估计的 infer 报告或可辨识的 joint 结果，
保存在 m2_inference/history/rules 下，内容哈希为版本。--output 保存此批版本选择。replay --versions 加载 E1/E3 两段示例的版本，
在等长、同背景的适用窗口逐段重用标定点，不内插 tick；两个窗口按顺序拼接仅为模型回放，非真实连续实验。

## 06 留出窗口挑战

在项目根目录运行 python3 run.py challenge --versions runs/demo05/versions.json --output runs/demo06/challenge.json。
从头运行时先用 infer 分别生成 E1/E3 报告，再用 record --reports 两份报告 --output runs/demo05/versions.json 锁定版本。
examples/holdout/challenge.json 中 inputs.condition 指标定背景，外层 condition 是留出条件。
转移假设为只有窗口执行资源改变，给定 R=0.8，其他标定条件继续适用。E1 用 0–10 tick，RNA 在 10–20 tick 评分。
样本标识跨训练与留出表须唯一。报告列出训练证据、版本、留出观测原始窗口、单位和预测减观测的偏差。
独立指样本和输出未进入拟合；全部数据为程序验收用合成数据。
