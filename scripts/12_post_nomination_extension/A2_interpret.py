#!/usr/bin/env python3
"""Write an internally sourced Chinese direction note for this scoped TXNL1 reanalysis."""
from pathlib import Path
import csv,sys
e=Path(sys.argv[1]).resolve();base=e/'results/locus'
def rows(n):
    with (base/n).open() as f:return list(csv.DictReader(f,delimiter='\t'))
def only(a,**kw):return next(x for x in a if all(x[k]==v for k,v in kw.items()))
qt=rows('TXNL1_QTL_context_audit.tsv'); parts=rows('TXNL1_aligned_effects.tsv');sig=rows('TXNL1_signal_pair_summary.tsv');sen=rows('TXNL1_QC_clean_ABF_sensitivity.tsv')
mono=only(qt,context='monocyte_BLUEPRINT');mus=only(qt,context='skeletal_muscle');sg=only(sig,context=mono['context']); hit=only(parts,context=mono['context'],rsid=sg['hit1'])
cs=rows('TXNL1_credible_set_members.tsv'); w=rows('TXNL1_H4_weighted_direction.tsv')[0];t=only(rows('TXNL1_TWAS_direction.tsv'),tissue='Muscle_Skeletal')
z=rows('TXNL1_LD_matrix_audit.tsv');qm=only(sen,context=mono['context']);qs=only(sen,context=mus['context'])
f=lambda x,k:float(x[k])
s=f"""# TXNL1 效应方向：同一个等位基因，同一个组织限定

**结果。** 证据最强的 BLUEPRINT 单核细胞中，{hit['rsid']} 的 {hit['aligned_effect']}（相对 {hit['aligned_other']}，GRCh38 chr18:{int(hit['GRCh38_position']):,}）与较高的 strict sciatica 风险（β={f(hit,'gwas_beta'):+.7f} log OR，SE {f(hit,'gwas_SE'):.7f}，P={f(hit,'gwas_P'):.5g}）及较高 TXNL1 表达（β={f(hit,'qtl_aligned_beta'):+.6f}，SE {f(hit,'qtl_SE'):.6f}，P={f(hit,'qtl_P'):.5g}）同向关联。两种 β 的单位不同，不能比较大小。信号级 SuSiE PP4={f(sg,'PP.H4.abf'):.6f}；**给定该共享信号 H4**，该 SNP 的条件后验为 {f(hit,'conditional_on_H4_SNP_PP'):.6f}，不是该基因为致病基因的概率。该分布总质量中，同号占 {f(w,'mass_same_sign'):.9f}，异号占 {f(w,'mass_opposite_sign'):.3g}；这是同一次拟合的描述，不是额外证据。单核细胞的 GWAS/QTL 95% 可信集各有 {sum(r['context']==mono['context'] and r['trait']=='GWAS' for r in cs)} / {sum(r['context']==mono['context'] and r['trait']=='QTL' for r in cs)} 个成员，单变异 PIP 见成员表，未以 PIP 乘积代替共享后验。

**不同 lead 的角色。** 单核细胞全 cis 区 ABF 输入含 {mono['n_common_ABF']} 个位点，GWAS lead 为 {mono['lead_gwas']}，eQTL lead 为 {mono['lead_qtl']}；{hit['rsid']} 是有 signed LD 参考的 SuSiE 共享信号两侧 hit。方向是同一 SNP、同一效应等位基因下的比较，不是任选两个 lead 比 β。七个背景的原 GWAS lead 标签均确为同号，但只有支持共享信号的背景才允许据此作方向解释。

**组织区分。** 骨骼肌训练的 FUSION 权重给出正向 Z={f(t,'marginal_Z_recomputed'):.8f}（归档 {f(t,'marginal_Z_archived'):+.4f}，q={f(t,'global_fdr'):.4g}，joint 归档 Z={f(t,'joint_Z_reported'):+.1f}）。预测模型为 {t['model']}，训练 N={t['training_sample_n']}；{t['n_nonzero_weights']} 个非零 SNP 权重中 {t['n_gwas_imputed']} 个输入 Z 按原 FUSION 的参考 LD 插补，{t['n_compare_to_independent_fullcis_z']} 个观测 Z 与同等位基因的全 cis 缓存经发布精度核对。其他四个组织没有 TXNL1 条目进入此次 FUSION 的可检验模型清单，不是四项阴性检验。骨骼肌 full-cis QTL ABF PP4={f(mus,'abf_PP4'):.6f}（中等），两侧 SuSiE 拟合均收敛，但肌肉 eQTL 未形成 95% 可信集，因此信号对 PP4 为不可报告，而非 0。颈髓和胫神经 ABF PP4 分别为 {f(only(qt,context='spinal_cord'),'abf_PP4'):.5f} 和 {f(only(qt,context='tibial_nerve'),'abf_PP4'):.5f}；不据此推断神经元中的表达效应方向。

**QC 与解释边界。** 使用 FinnGen GRCh38 ALT log OR 与 eQTL Catalogue GRCh38 ALT 效应；MAF 不是 EAF。QTL 的 ALT 频率另由公布的 AC/AN 算出，在部分背景并不严格等于报告的 minor frequency 转换，未用于定方向；按原流程 ABF 使用原 MAF。所有归档 SNP 的 β 均由两个原始区域输入逐项核对，七个 TXNL1 背景没有额外 REF/ALT 互换。与之不同，进 SuSiE 时须将两侧效应同时变换到 PLINK BIM A1，单核细胞 / 骨骼肌分别翻转 {z[0]['flip_to_bim_A1']}/{z[0]['n_reference_snps']} 和 {z[1]['flip_to_bim_A1']}/{z[1]['n_reference_snps']} 个。使用 489 人 EUR 参考；原文本 LD 逐元素与 .bed 直接重算的一致性为最大绝对差 <5.1×10⁻⁷。文本矩阵最小特征值约 −5.8×10⁻⁶，而无缺失基因型重新得到的最小特征值在 ±3×10⁻¹⁴ 内，符合有限样本矩阵的低秩和文本舍入，未修改原 LD。强度量化不进入本次遗传计算。

保留原分析结果并另行去除多等位/身份不唯一变异重新计算同先验 ABF：单核细胞排除 {qm['n_removed']} 行，PP4 从 {f(qm,'archived_PP4'):.6f} 变为 {f(qm,'clean_PP4'):.6f}；骨骼肌排除 {qs['n_removed']} 行，从 {f(qs,'archived_PP4'):.6f} 变为 {f(qs,'clean_PP4'):.6f}。回文但两源的 GRCh38 坐标、正链 REF 和 ALT 全部一致且唯一的记录可以定向。ABF 变异先验为 p1=p2=10⁻⁴、p12=10⁻⁵；原版本 coloc.susie 实际返回 p1=p2=10⁻⁴、p12=5×10⁻⁶。只复现原本纳入的单核细胞、骨骼肌二个 SuSiE 背景，不把其余五个“未运行”错写成“无共享信号”。完整统计中出于没有原始表型方差，coloc 对定量 trait 以 N/MAF/方差估计 sdY；部分弱 QTL 触发原软件的弱区域信号提示。原始发布的 nominal P 保留，未用正态近似替代 QTL 回归 P 值。

**实验层面的回答。** 骨骼肌的遗传预测表达、单核细胞中该等位基因的表达效应和培养的人感觉神经元中的急性敲低/回补是三种不同的问题。前两项加强了候选基因及组织背景的解释，并没有测到 DRG 感觉神经元内的同一 eQTL，也不能规定培养细胞转录或代谢反应的方向、临床患病之后的表达变化或治疗方向。本轮未重算、认定或改写任何湿实验结果。

**溯源。** 详见 TXNL1_QTL_context_audit、TXNL1_aligned_effects、TXNL1_TWAS_direction、TXNL1_signal_pair_summary、TXNL1_credible_set_members、TXNL1_susie_shared_posterior、TXNL1_LD_matrix_audit、TXNL1_QC_clean_ABF_sensitivity 以及 inputs_manifest/A2_inputs.tsv。FinnGen 字段：[release data description](https://finngen.gitbook.io/documentation/data-description)；eQTL Catalogue：[官方字段表](https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources/blob/master/tabix/Columns.md) 与 [FAQ](https://www.ebi.ac.uk/eqtl/Data_access/)。全量局部基因型、GWAS/QTL 区域行、逐权重细节和两套完整 RDS 仅留在西柚云项目；审阅包使用精简结果。
"""
(base/'TXNL1_direction_interpretation.md').write_text(s,encoding='utf8')
