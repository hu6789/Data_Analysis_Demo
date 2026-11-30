# DA_ECR 第一批材料
先读 sources.tsv、panel_audit.tsv 和 comparability.tsv。input 中每张表都有同名 spec。source 中为固定版本 CellML。C6 为大鼠胶质瘤，MCF-7 和 HEK293 为人细胞。ARE 与 SRE 是相距约1 kb 的区域，PCR扩增片段分别为200和106 bp。剪切片段平均约300 bp；无法按单个motif解释。未取得补表、逐重复观测或图5的定量条带。未报告、未核实、未提取各自保留。定性“消失”或“无明显影响”均无可确认的数值零或检测限。
## 历史更新
在 gene/EGR1 与 node/ATF5 下检索 5A 的同一证据。5A 加强了修饰相关的局部占位解释，同时削弱了“ATF5只靠减少全细胞pELK1起效”。ELK1 相关的 PD 与 EGF 行另关联 node/ELK1；部分证据同时涉及两种TF，双重引用见 spec。4D保留删除SRE后剩余相对响应，提示还可研究其他输入。G11 保留另一背景中总ELK1的结合历史。独立 GeneBase 斜率、绝对占位率、起始或翻译速率、撤除刺激后记忆仍待约束。3D 的范围或下界保存在 qualifier/lower/upper，导入后 value 为 null。
## 计算核对
v10 的化学计量贡献依次为 −v10、−v10、+v10。模型起点 v10=0，因为 R_G=0；完整模型由v9产生R_G，并由v11消耗R_G_S。代入测试状态 R_G=2、SOS=10、R_G_S=1 nM 得 0.14 nM/s。局部平衡比值6 nM。B06 重绘的 Grb2 曲线只作组合核对；模型全受体结合Grb2为 R_G+R_G_S+R_Sh_G+R_Sh_G_S，直接池为前两项。对应受体结合SOS的模型量为 R_G_S+R_Sh_G_S；本批没有将它作为实测值。C96的游离蛋白KD为400 nM。模型初始EGF=680 nM是文件内部变量；与实验培养液剂量分列。
## 导入
将 batch01 解压到 ~/DA_ECR/inputs/，从项目根目录运行。首次核对可使用独立的 history 目录。
```bash
for t in inputs/batch01/input/*.tsv; do
  python3 run.py ingest "$t" --spec "${t%.tsv}.spec.json" --history-dir history_batch01 || break
done
python3 run.py history gene EGR1 --history-dir history_batch01
python3 run.py history node ELK1 --history-dir history_batch01
```
本批验证了 TSV/JSON 映射、关联字段、化学计量及数值范围。项目本机 ingest、模型组装和冻结执行尚未实跑。
