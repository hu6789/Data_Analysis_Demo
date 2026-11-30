# 第三批：ELK1 回补到 RNA 输出
来源 Gualdrini et al. 2016, PMID 27867007, PMC5179500, GSE75667, Fig.4A/B 与 Table S5。原补表 mmc6.xls 随包，取第一工作表第15行 Fos 和第51行 Egr1，第 Z–AO 列。Fig.4H 另以 qRT-PCR 比较 ELK1 与 SAP1；图展示多基因面板，本批未从该图提取各基因单独权重。补表链接 https://pmc-oa-opendata.s3.amazonaws.com/PMC5179500.1/mmc6.xls 。
rna.tsv 是唯一导入表。comparisons.tsv 为每一构建内部的刺激前后比较，不重复入库。0.3% FCS 基线与刺激后30分钟的样本是条件配对，非同一细胞。原表已归一化，保留零计数；基线为零不计算倍数。低基线可使倍数看起来很大。独立重复和误差未在这些单元格分列。第二批基因修饰和本批RNA可按基因、背景、构建、时间作条件级比较；无逐样本配对证据。前一研究的RNA-seq在后续研究中被复用，应去重，不能算独立复现。
历史：相同gene和ELK1对象下新增对照、WT回补、ΔFW与nonA的相对RNA观测。ELK1索引表示扰动背景，空载体行是其对照。内含子reads是RNA积累的代理，不标定每拷贝起始。比较WT与载体应同时报告原计数与各自诱导倍数。
