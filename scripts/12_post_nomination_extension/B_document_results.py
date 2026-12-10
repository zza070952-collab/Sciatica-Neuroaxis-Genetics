"""Form the module note directly from completed outputs; verify protected inputs still match baseline."""
from pathlib import Path
import sys,hashlib,gzip,zipfile,pandas as pd
r,e=map(lambda s:Path(s).resolve(),sys.argv[1:]); dr=e/'results/drg'
def read(p):return pd.read_csv(p,sep='\t')
m=read(e/'inputs_manifest/B_inputs.tsv')
for _,x in m.iterrows():
    path=r/x.path; h=hashlib.sha256()
    with path.open('rb') as z:
        for s in iter(lambda:z.read(1024*1024),b''):h.update(s)
    assert h.hexdigest()==x.sha256
t=read(dr/'DRG_MAGMA_gene_property_all.tsv');a=t[t.analysis.isin(['primary','noMHC','LDH_structural']) & t.P.notna()]
# Store the exact bytes read by MAGMA, separately from the rounded display/export table.
with zipfile.ZipFile(dr/'DRG_exact_primary_model_inputs.zip','w',compression=zipfile.ZIP_DEFLATED,compresslevel=9) as z:
    for n in ('primary_Mechanoreceptor.tsv','primary_Nociceptor.tsv','covar_primary.tsv'):
        z.write(e/'work/B'/n,arcname=n)
qc=read(dr/'DRG_dataset_qc.tsv');g=read(dr/'DRG_gene_mapping_audit.tsv').set_index('mapping_status').n_genes;cs=read(dr/'DRG_class_eligibility.tsv')
fr=read(dr/'DRG_LODO_summary.tsv'); flags=read(dr/'DRG_donor_profile_diagnostics.tsv'); corr=read(dr/'DRG_covar_correlations.tsv').set_index('profile')
lines=['# 成人 DRG 的 MAGMA gene-property 检验','',
'结论：严格 Sciatica 的连续 gene-property 主检验未发现经两类 BH 校正的正向关联。这是一项有效完成的阴性增补，不是需要换数据集的失败。正常 DRG 中的候选基因表达定位与本次全 GWAS 统计检验回答不同问题。','',
'## 数据与先验锁定','',
f'GSE168243：官方六份已处理 GEO CSV 共 {qc.raw_nuclei.sum():,} 个核；重新执行既有 ≥200 基因、线粒体 ≤20% 后有 {qc.qc_nuclei.sum():,} 个核，{qc.shared_h5ad_features.iloc[0]:,} 个全特征。逐份比较原始整型计数与 H5AD counts 层，所有保留基因和核逐值一致。根据 GEO 与冻结的 donor key，hDRG3/hDRG5 合并，共 {qc.donor_key.nunique()} 名独立供体，核非生物学重复。','',
'作者发表了精细亚型，但 GEO 该系列提供六份计数 CSV；论文列出的 SeqSeek 入口未取得可对原始 barcode 一一核验的作者亚型标签。因此没有把作者分型移植到此对象；采用与 GWAS 无关的、原项目锁定的 broad marker 标签，未重聚类。该组织参考经 NeuN 富集，不能代表未经选择的整块 DRG 的组成。每类在同一供体内先合并重复制备，供体须≥20核、每类须≥3个合格供体，每类相同规则。','',
'| 冻结标记程序 | 分配核数 | 有≥20核的供体 | 分析状态 |','|---|---:|---:|---|']
for row in cs.itertuples(index=False):lines.append(f'|{row.marker_program}|{row.assigned_nuclei_total}|{row.eligible_donors}|{row.eligibility}|')
lines+=['',f'对每个核计算自然对数 log(1+CP10K)，包括真实零表达；先算同一供体同类的均值，再在同类内按合格供体等权，最后在合格类间等权求 Average。原 NCBI37.3 symbol→Entrez 严格一对一映射；无别名猜测。{g["mapped_before_expression_filter"]:,} 个在原完整 MAGMA 宇宙中匹配，其中 {g["all_eligible_classes_zero"]:,} 个在两类均无表达，最终 {g["included"]:,}/{g["MAGMA_full_primary_universe"]:,}（{100*g["included"]/g["MAGMA_full_primary_universe"]:.2f}%），超过锁定的60%与8,000基因门槛。','',
'## 官方 MAGMA v1.10 结果','',
'在每个模型中仅检验一列细胞表达，条件协变量为 Average。使用原±10 kb、GRCh37/1000G EUR的 genes.raw，保留 MAGMA 基因间相关结构及原默认技术变量（基因大小、密度、逆MAC及其对数）。单侧正向检验；每个性状/敏感性各自对两类检验做BH，Bonferroni 同列，未以较宽松阈值替代。','',
'|分支|类别|供体|核|基因|β|SE|单侧P|BH q|Bonf. P|','|---|---|---:|---:|---:|---:|---:|---:|---:|---:|']
for x in a.itertuples(index=False):
    lines.append(f'|{x.analysis}|{x.celltype}|{x.N_donors}|{x.N_cells}|{x.N_genes:.0f}|{x.beta:.6g}|{x.SE:.5g}|{x.P:.5g}|{x.BH_q:.5g}|{x.Bonferroni_P:.5g}|')
lines+=['',f'两类表达特征的 Pearson r={corr.loc["Mechanoreceptor","Nociceptor"]:.4f}。Average 仅由这两类构成，不能由本模型比较神经元与非神经元的总体富集。每个表达协变量各自被 MAGMA 默认截至均值±5 SD，因此两次系数不必完全互为相反数。去 MHC 没有改变结论；LDH 为同 release 结构参照，不是独立复制。GSE249746 未启用，原因是主数据通过门控而不是统计结果。','',
'## 供体稳定性与核对','']
for x in flags[flags.trigger].itertuples(index=False):lines.append(f'- 触发留一供体：{x.celltype} 的 {x.donor} 占合格核数 {100*x.cell_share:.2f}%，与其他供体的表达 Spearman ρ={x.profile_vs_others_spearman:.3f}。实际主分析已供体等权。')
for x in fr.itertuples(index=False):lines.append(f'- {x.celltype}：5 个留一供体模型中可估 {x.leave_one_donor_runs} 个；β 从 {x.beta_min:.5g} 到 {x.beta_max:.5g}；q 从 {x.q_min:.5g} 到 {x.q_max:.5g}。')
for x in t[t.status.str.startswith('NOT_ESTIMABLE')].itertuples(index=False):lines.append(f'- {x.analysis} / {x.celltype}：官方 MAGMA 报与条件变量共线；未调整协变量、阈值或更换算法以获得估计。')
lines+=['','留一供体是同一 GWAS 下的表达稳定性诊断，不是外部重复。若某个留一分支的一类不可估，保留该类为 NA；对另一类的校正仍保留两项计划检验的家族大小。所有输入 SHA256 在结束时重新核对一致。原始依赖库加载失败、修复环境后的准备与官方模型成功/失败日志均保留。','',
'本增补宜在补充结果报告，正文若提及，用“未得到经多重校正的细胞类别关联”而不是“证明感觉神经元富集”。不证明也不排除 TXNL1 在具体细胞类别的调控作用。','',
'来源：GSE168243（https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE168243）；Nguyen et al.（https://doi.org/10.7554/eLife.71752）；FUMA 官方基因属性模型（https://fuma.ctglab.nl/tutorial#celltype）；项目已安装的 MAGMA v1.10 手册，第18、20–21、24页；Toikumo et al.（https://doi.org/10.1172/JCI197583，与其同时采用 S-LDSC 的研究不同，此处仅使用 MAGMA）。']
(dr/'DRG_module_report_zh.md').write_text('\n'.join(lines)+'\n',encoding='utf8')
print('Rehashed',len(m),'input files; none changed.')
