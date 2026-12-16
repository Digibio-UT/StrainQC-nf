#!/bin/bash
#SBATCH -J lr_bench
#SBATCH -A ealloc_bioeng_h-1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 12:00:00
#SBATCH -o /gpfs/helios/projects/dtu_project/longread_bench/logs/bench_lr_%x_%j.log
# NB: Sniffles2 skips contigs < 1 Mb unless --all-contigs is given (plasmids, most yeast chromosomes).
# Generic long-read benchmark on real reads vs an edited reference (see sv_truth.py).
# Set via sbatch --export=ALL,NAME=...,READS=...,GBK=...,PLATFORM=ont|hifi,GSIZE=4.7m,PRESET=ecoli|auto,
#   SNPS=1000,INDELS=200,MODELS="<clair3 model> ...",PLOIDY=haploid|diploid
#   1) background: align to the unedited reference, call SVs and small variants (real strain differences)
#   2) truth: edited reference + truth VCFs (sv_truth.py build)
#   3) align to edited reference; Clair3 -> rtg vcfeval; Sniffles2 / cuteSV / Flye assembly -> truvari
set -uo pipefail
export TERM=dumb
B=/gpfs/helios/projects/dtu_project/longread_bench
W=$B/runs/$NAME; mkdir -p $W; cd $W
P="python3 $B/sv_truth.py"
T=${SLURM_CPUS_PER_TASK:-8}
module load miniconda3; eval "$(conda shell.bash hook)"
conda activate $HOME/.conda/envs/strainqc-longread
export PATH="$PATH:$HOME/.conda/envs/strainqc-lr-bench/bin"   # scoring tools after the pipeline tools
CM=$CONDA_PREFIX/bin/models
case $PLATFORM in
  ont)  MM=lr:hq;    C3P=ont;  FLYE=--nano-hq
        CUTESV="--max_cluster_bias_INS 100 --diff_ratio_merging_INS 0.3 --max_cluster_bias_DEL 100 --diff_ratio_merging_DEL 0.3";;
  hifi) MM=map-hifi; C3P=hifi; FLYE=--pacbio-hifi
        CUTESV="--max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5";;
esac
PL=""; [ "${PLOIDY:-haploid}" = haploid ] && PL="--haploid_precise"
BG_MODEL=${MODELS%% *}

clair3() {  # bam ref model outdir
  [ -s $4/merge_output.vcf.gz ] || run_clair3.sh --bam_fn=$1 --ref_fn=$2 --threads=$T --platform=$C3P \
    --model_path=$CM/$3 --output=$4 $PL --include_all_ctgs > $4.log 2>&1
}
align() {  # ref out.bam
  [ -s $2.bai ] || { minimap2 -ax $MM -t $T $1 $READS 2>/dev/null | samtools sort -@4 -o $2 && samtools index $2; }
}

echo "== $NAME: $PLATFORM $PRESET ploidy=${PLOIDY:-haploid}"; date
seqkit stats -a -T $READS | cut -f2,4,5,7,13,17

echo "== background vs unedited reference"; date
$P fasta $GBK orig.fa; samtools faidx orig.fa
align orig.fa orig.bam
mosdepth -t 4 -n orig_cov orig.bam; tail -1 orig_cov.mosdepth.summary.txt | cut -f1,4
sniffles --all-contigs --input orig.bam --reference orig.fa --vcf bg_sniffles.vcf --threads $T >/dev/null 2>&1
mkdir -p cutesv_bg; cuteSV orig.bam orig.fa bg_cutesv.vcf cutesv_bg $CUTESV --genotype -t $T >/dev/null 2>&1
clair3 orig.bam orig.fa $BG_MODEL clair3_bg
bcftools view -f PASS clair3_bg/merge_output.vcf.gz -Ov -o bg_small.vcf
for v in bg_sniffles.vcf bg_cutesv.vcf bg_small.vcf; do echo "  $v: $(grep -v '^#' $v | awk '$7=="PASS"' | wc -l) PASS"; done

echo "== truth"
$P build $GBK bg_sniffles.vcf bg_cutesv.vcf --bg-small bg_small.vcf --preset $PRESET \
  --snps ${SNPS:-1000} --indels ${INDELS:-200} --out truth
M=truth/mutref.fa; samtools faidx $M
for f in truth/truth.vcf truth/truth_small.vcf; do bcftools sort -Oz -o $f.gz $f 2>/dev/null && tabix -f -p vcf $f.gz; done
[ -d mut.sdf ] || rtg format -o mut.sdf $M >/dev/null

echo "== align to edited reference"; date
align $M mut.bam
samtools flagstat mut.bam | sed -n 1,2p

echo "== small variants (Clair3)"; date
for MODEL in $MODELS; do
  clair3 mut.bam $M $MODEL clair3_$MODEL
  V=clair3_$MODEL/merge_output.vcf.gz
  echo "calls (PASS): $(bcftools view -f PASS -H $V | wc -l)"
  for REG in all unique repeats; do
    BED=truth/include_small.bed; [ $REG != all ] && BED=truth/include_small_$REG.bed
    O=eval_${MODEL}_$REG; rm -rf $O
    rtg vcfeval -b truth/truth_small.vcf.gz -c $V -t mut.sdf -e $BED --squash-ploidy --output-mode=split -o $O > $O.log 2>&1 \
      || { echo "vcfeval failed: $O"; tail -3 $O.log; continue; }
    for TY in snps indels; do
      tp=$(bcftools view -H -v $TY $O/tp-baseline.vcf.gz | wc -l); fn=$(bcftools view -H -v $TY $O/fn.vcf.gz | wc -l)
      tpc=$(bcftools view -H -v $TY $O/tp.vcf.gz | wc -l);         fp=$(bcftools view -H -v $TY $O/fp.vcf.gz | wc -l)
      awk -v m=$MODEL -v r=$REG -v t=$TY -v tp=$tp -v fn=$fn -v tpc=$tpc -v fp=$fp 'BEGIN{
        rec=(tp+fn)?tp/(tp+fn):0; pre=(tpc+fp)?tpc/(tpc+fp):0; f1=(rec+pre)?2*rec*pre/(rec+pre):0;
        printf "RESULT\t%s\t%s\t%s\tTP=%d\tFN=%d\tFP=%d\trecall=%.4f\tprecision=%.4f\tF1=%.4f\n",m,r,t,tp,fn,fp,rec,pre,f1}'
    done
  done
done

echo "== SVs"; date
sniffles --all-contigs --input mut.bam --reference $M --vcf sniffles.vcf --threads $T >/dev/null 2>&1
mkdir -p cutesv_tmp; cuteSV mut.bam $M cutesv.vcf cutesv_tmp $CUTESV --genotype -t $T >/dev/null 2>&1
[ -s flye/assembly.fasta ] || flye $FLYE $READS -g $GSIZE -t $T -o flye >/dev/null 2>&1
grep -E "^\s*(Total length|Fragments|Largest frg|Mean coverage)" flye/flye.log | tail -4
minimap2 -cx asm5 --cs -t $T $M flye/assembly.fasta 2>/dev/null > asm.paf
sort -k6,6 -k8,8n asm.paf | paftools.js call -f $M -L 10000 -l 1000 - 2>/dev/null \
  | awk 'BEGIN{OFS="\t"} /^#/{print;next} {d=length($5)-length($4); if(d>=50||d<=-50) print}' > asm_indels.vcf
$P paf_inv asm.paf asm_inv.vcf $M
for C in sniffles cutesv asm_indels asm_inv; do
  bcftools sort -Oz -o $C.sorted.vcf.gz $C.vcf 2>/dev/null && tabix -f -p vcf $C.sorted.vcf.gz
  PO=""; case $C in sniffles|cutesv) PO="--passonly";; esac
  rm -rf tv_$C
  truvari bench -b truth/truth.vcf.gz -c $C.sorted.vcf.gz -o tv_$C --includebed truth/include.bed \
    --pctseq 0 --pctsize 0.5 --pctovl 0 --refdist 1000 --sizemin 50 --sizemax 1000000 $PO >tv_$C.log 2>&1 \
    || { echo "truvari failed: $C"; tail -3 tv_$C.log; continue; }
  python3 -c "import json;s=json.load(open('tv_$C/summary.json'));print('SV_RESULT\t$C\tTP={}\tFN={}\tFP={}\trecall={:.3f}\tprecision={:.3f}'.format(s['TP-base'],s['FN'],s['FP'],s['recall'] or 0,s['precision'] or 0))"
  echo "  fn: $(bcftools query -f '%INFO/EVENT ' tv_$C/fn.vcf.gz 2>/dev/null)"
  echo "  fp: $(zcat tv_$C/fp.vcf.gz 2>/dev/null | awk '!/^#/{t=$8; sub(/.*SVTYPE=/,"",t); sub(/;.*/,"",t); if(t==$8) t=length($5)-length($4); printf "%s:%s:%s  ",$1,$2,t}' | cut -c1-600)"
done
rm -f orig.bam orig.bam.bai   # keep mut.bam for inspection; orig.bam is only needed for the background
echo "== done"; date
