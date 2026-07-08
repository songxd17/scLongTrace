# scLongTrace 分析框架

## 目标

本框架用于从单细胞三代测序 variant 数据中识别高可信 somatic mutations，
并以 paired blood WGS 作为个体 germline reference 去除胚系背景。最终将
这些高可信 somatic mutations 转换成单细胞 genotype matrices，用于
SNP tracing、mutation tracing、clone 结构分析和细胞谱系关系推断。

整体逻辑是：

```text
single-cell long-read variants
        +
paired blood WGS germline variants
        |
        v
germline/background filtering
        |
        v
candidate somatic variants
        |
        v
high-confidence somatic calling
        |
        v
somatic mutation set
        |
        v
single-cell genotype matrices
        |
        v
clone / isoform / tracing analysis
```

## 1. Germline / Background Filtering 层

### 输入

- 单细胞三代 variant calls
- paired blood WGS germline VCF
- reference genome
- population database，例如 gnomAD/dbSNP，可选
- blacklist / low complexity / homopolymer / segmental duplication BED，可选
- panel of normals，可选

### 目标

这一层的目标是尽早去掉明显不是 somatic 的位点，包括：

- 出现在 paired blood WGS 中的 germline SNP/indel
- 高人群频率变异
- 低复杂度、同聚物、重复区域中的不可靠位点
- 三代测序系统性错误热点
- strand/read-position/mapping 质量异常位点
- 多等位混乱位点
- 覆盖不足或支持 reads 太少的位点

### 输出

```text
candidate_somatic_variants.tsv
candidate_somatic_variants.vcf
```

`candidate_somatic_variants.tsv` 保留所有候选位点和过滤标签，便于人工审阅
和参数回溯；`candidate_somatic_variants.vcf` 只输出候选 somatic 位点，便于
和下游工具衔接。

## 2. High-confidence Somatic Calling 层

这一层不采用“blood 里没有就算 somatic”的宽松规则，而是综合 blood WGS、
单细胞支持度、区域风险和技术噪声进行二次判定。

### 每个位点建议记录字段

- `CHROM / POS / REF / ALT`
- `total_depth`
- `alt_count`
- `VAF`
- `support_cell_count`
- 每个 cell 的 coverage
- 每个 cell 的 ALT count
- mapping quality / base quality / read support
- 是否位于 blacklist / homopolymer / repeat region
- blood WGS 中对应位点的 depth 和 ALT count
- germline filter 状态
- final filter 状态

### 核心判定逻辑

```text
PASS somatic =
  blood WGS 中无 ALT 支持或 ALT 支持极低
  AND 单细胞中有足够 ALT read 支持
  AND 至少若干细胞支持该突变
  AND 不在高风险区域
  AND 不属于人群常见变异
  AND 不符合三代测序错误模式
```

### 输出

```text
high_confidence_somatic.tsv
```

该文件是 tracing 层的核心 variant set。

## 3. SNP / Mutation Tracing 层

拿到高可信 somatic 位点后，将每个位点在每个细胞中的状态转换成矩阵。

### 输出矩阵

```text
AltMatrix.tsv
DpMatrix.tsv
VAFMatrix.tsv
BinaryMatrix.tsv
```

矩阵形式：

```text
variant_id        cell_1    cell_2    cell_3
chr1:123:A>T      1         0         NA
chr2:456:G>C      0         1         1
```

### BinaryMatrix 定义

```text
1  = 有足够 ALT 支持，判定 mutated
0  = 有足够覆盖，但无 ALT 支持，判定 wildtype
NA = 覆盖不足，无法判断
```

### 下游 tracing

基于这些矩阵可以继续做：

- 细胞间 mutation sharing
- clone/subclone clustering
- mutation-based lineage tree
- sample identity tracing
- 与 germline SNP haplotype/phasing 结合
- read-backed phasing：如果三代 reads 足够长，可把 somatic mutation 和 nearby germline SNP 连起来

## 4. SCITE-RNA Cell Lineage 层（可选）

SCITE-RNA 与 BnpC/SBMClone 并列使用，但回答的问题不同。BnpC 和 SBMClone
输出离散 clone；SCITE-RNA 使用 informative variants 的逐细胞 REF/ALT
read counts，联合优化 cell lineage tree 和 mutation tree。

这一层输出：

- `CellLineageEdges.tsv`
- `CellLineageTree.nwk`
- `MutationPlacements.tsv`
- `SCITERNASummary.tsv`

它可用于判断 novel-isoform-positive cells 是否位于相同谱系分支，以及相关
marker variants 更接近 trunk mutation 还是 branch mutation。离散 clone 的
cell-type 和 isoform enrichment 仍由原 clone-calling 分支完成。

## 5. Clone Refinement / Subclonal Decomposition 层

当第一轮 clone calling 已经找到一个目标 parent clone 后，可以在
`scLongTrace` 内部继续做一轮 clone-internal refinement，用来把一个较粗的
clone 进一步拆成更细的 subclones。

### 输入

- 一个选定的 target clone ID
- 该 clone 内的全部 cells
- 该 clone 对应的 ALT / DP / VAF / Binary genotype matrix
- 可选：cell type annotation、CNV annotation、novel isoform expression、
  target transcript-positive cells

### 核心流程

1. 从 `CellCloneAssignment.tsv` 提取目标 clone 的所有细胞。
2. 只在这些细胞内部重建 clone-specific variant-by-cell matrix。
3. 在 clone 内部重新做一轮 local filtering，去掉：
   - 几乎所有细胞共享的 trunk variants
   - 支持细胞过少的位点
   - 覆盖过低或 missingness 过高的位点
   - 明显受三代测序噪声影响的不稳定位点
4. 保留在 clone 内部仍然有差异的 informative variants，并按
   within-clone heterogeneity 排序。
5. 基于这个 clone-specific matrix 再跑一轮 subclonal inference，可以继续
   使用 `BnpC` 或 `SBMClone`。
6. 将得到的 subclone assignment 映射回下游信息，查看：
   - 哪些 subclone 是 PAAD / cancer-enriched
   - 哪些 subclone 更富集 novel isoform
   - 同一大 clone 内部是否存在 lineage-state split

### 输出

```text
SelectedClone.VariantCellLong.tsv.gz
SelectedClone.HighVarianceMarkers.tsv
SelectedClone.SubcloneAssignment.tsv
SelectedClone.SubcloneSummary.tsv
SelectedClone.SubcloneCelltypeSummary.tsv
SelectedClone.SubcloneIsoformEnrichment.tsv
```

### 作用

这个模块不是重新做全样本 clone discovery，而是对一个已经识别出的
parent clone 做二次局部重建。

它主要帮助区分三类信息：

- `trunk variants`：定义 parent clone 的共享突变
- `branch variants`：把该 clone 继续拆成多个 subclones 的分支突变
- `state-associated subclones`：在 cancer phenotype、novel isoform 或
  cell state 上进一步分化的子群

一句话概括：

`clone refinement = 对选定 clone 再做一轮 variant-driven local reconstruction，
从 coarse clone 继续拆出 finer subclones，再看这些 subclones 在 cancer、
isoform 和 cell state 上的分化。`

## 与 LongSom 的关系

LongSom 提供了一个有价值的设计参考：先做 background filtering，再把
somatic variants 转成 single-cell genotype matrix，最后做 clonal
reconstruction。但 LongSom 主要面向 long-read single-cell RNA-seq，并以
cancer/non-cancer pseudo-bulk、gnomAD、RNA-editing database 和 PoN
作为背景过滤来源。

`scLongTrace` 的重点不同：

- 使用 paired blood WGS 作为更直接的个体 germline reference
- 更强调 paired sample 场景下的 somatic tracing
- 更强调 clone 与 novel isoform 的连接
- 支持对单个目标 clone 继续做 refinement / subclonal decomposition
