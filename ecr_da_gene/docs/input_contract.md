# 01 输入契约

dataset.json 按表登记来源、方法、背景、对象和 CSV/TSV 列映射。相对路径以配置文件为基准。每个输出单独指定 quantity、尺度、归一方式、可用去向和时间列。同表多输出保留同一行身份。例表中的所有数据和 TF–CRE–Gene 对应均为虚构。

columns 使用 value 或 numerator 与 denominator。比例保留分母定义。已报告比例可只有 value。空字符串和 NA 表示数值缺测；0 是数值。分母为零可导入，后续整理时比例为缺测。mark_signal 的参考组均值为 1，数值沿用原尺度。通用 value 映射也可表示 occupancy_signal，须声明相对尺度和参照。

time 指定 point 或 start/end，另填 time_unit（s/min/h）。同一 RNA 表中，开放比例是窗口起点状态，产生量是整窗累计。示例的 20 条/拷贝对应 10 分钟窗口；起点测量并未证明窗口内状态恒定。

task.json 单独列目标、公式版本、可用表、条件及正数 tick_seconds。各条件参数的 kind 可用 reference 或 known（带 value）、shared_unknown（带 symbol）或 unknown（仅 kind）。两组写相同 symbol 表示同一个未知量，各自写 unknown 表示独立未知。未知量不填 1。公式名和去向在本批作为声明保存，之后由关系库匹配。

运行 python3 run.py validate，或加 --dataset PATH --task PATH。退出码 0 表示校验成功，2 表示输入错误。校验仅检查输入，不拟合规律。
