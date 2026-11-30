# Gene–TF 第二批：同研究 Egr1 / Fos
来源 https://pmc.ncbi.nlm.nih.gov/articles/PMC5364370/ ，补表 https://pmc-oa-opendata.s3.amazonaws.com/PMC5364370.1/mmc3.xlsx 。原sheet S2A，Egr1第161行、Fos第253行。GSE75667 提供该研究所用部分原始数据；此处以补表数值为准。保留正式基因名，历史索引沿用大写编号，以物种和context筛选。GSE45888 的 NIH3T3 血清刺激与 Elk1/Sap1/Net/SRF 占位数据是独立来源，本包尚未纳入其基因逐项数值。
## 可比性与历史
分别以每基因、每读数、每背景的刺激前值归一化。同一抗体、同一条件可作跨基因响应幅度比较。各抗体标尺独立。总RNA与内含子计数各自使用本基线，跨基因绝对counts受转录本长度等影响。内含子信号可反映转录响应，缺少每细胞或每等位基因起始标定。H3K9acK14ac须保留联合表位身份。TKO同时缺三个TCF，不能拆分各个TF效应。TKO+空载体和TKO+ELK1回补可在各自基线下比较响应，但表达变体和WT背景分别存储。原时间序列30 min来自独立实验，经作者对齐标尺；重复编号与误差在本表未逐项给出。
历史新增：gene/EGR1、gene/FOS 与 node/ELK1 可检索人Elk1在小鼠TKO背景下的回补与突变体对照。原C6实验保留EGF、ARE/SRE与ATF5的位点证据。跨论文并列参考，禁用混合背景拟合。局部标记信号不能直接给出GeneBase或B类TF权重。
## 描述性拟合与前向预测
候选形状 y(t)/y(0)=1+A*(1-exp(-k*t))，仅为本批提出的阶跃响应描述式。每种标记分别训练，固定Egr1实测0分钟为基线，训练5和15分钟；k在10^-4..10/min取10001点对数网格，各k下最小二乘求A。Egr1的30分钟留出。冻结A和k，对Fos仅提供0分钟自身基线，预测5、15、30分钟；相对误差=(预测-实测)/实测。holdout.tsv包含所有点。边界解表示速率无法可靠估计；两个训练点无法检验函数形状。该流程没有运行DA_ECR冻结graph；TF占位到RNA的动力学尚未拟合。
## 使用
在项目根目录解压至 inputs/，固定数据路径。在已有第一批的历史目录追加：
```bash
for t in inputs/batch02/input/*.tsv; do
  python3 run.py ingest "$t" --spec "${t%.tsv}.spec.json" --history-dir history_batch01 || break
done
python3 run.py history node ELK1 --history-dir history_batch01
```
