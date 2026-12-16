#!/bin/bash
#SBATCH -J lr_diploid
#SBATCH -A ealloc_bioeng_h-1
#SBATCH -c 8
#SBATCH --mem=32G
#SBATCH -t 08:00:00
#SBATCH -o /gpfs/helios/projects/dtu_project/longread_bench/logs/bench_diploid_%j.log
# In-silico diploid (HiFi): S288C FCM081 50x + W303 50x vs R64. Truth = W303-vs-R64 differences from the
# W303 hifiasm assembly, heterozygous, in regions covered by exactly one W303 contig (sv_truth.py diploid).
# Negative control: FCM082 (S288C prototrophic diploid, expected homozygous) -> heterozygous calls are false.
set -uo pipefail
export TERM=dumb
B=/gpfs/helios/projects/dtu_project/longread_bench
D=$B/data
W=$B/runs/diploid_s288c_w303; mkdir -p $W; cd $W
P="python3 $B/sv_truth.py"
T=8
module load miniconda3; eval "$(conda shell.bash hook)"
conda activate $HOME/.conda/envs/strainqc-longread
export PATH="$PATH:$HOME/.conda/envs/strainqc-lr-bench/bin"
CM=$CONDA_PREFIX/bin/models
R=$D/yeast_ref/R64.fa
CUTESV="--max_cluster_bias_INS 1000 --diff_ratio_merging_INS 0.9 --max_cluster_bias_DEL 1000 --diff_ratio_merging_DEL 0.5"
BG=$B/runs/hifi_fcm081   # background (FCM081 vs R64) from the haploid HiFi run

echo "== mix 50x + 50x"; date
[ -s mix.fastq.gz ] || {
  rasusa reads -c 50 -g 12.1mb -s 1 -o s288c_50x.fastq.gz $D/yeast_fcm081/SRR37344462_hifi.fastq.gz 2>/dev/null
  rasusa reads -c 50 -g 12.1mb -s 2 -o w303_50x.fastq.gz $D/yeast_w303/SRR31438604_hifi_100x.fastq.gz 2>/dev/null
  cat s288c_50x.fastq.gz w303_50x.fastq.gz > mix.fastq.gz && rm -f s288c_50x.fastq.gz w303_50x.fastq.gz; }
seqkit stats -a -T mix.fastq.gz | cut -f4,5,7,13,17

echo "== truth"
$P diploid $D/yeast_w303/w303_vs_R64.vcf $D/yeast_w303/w303_confident.bed $R.fai \
  --bg-sv $BG/bg_cutesv.vcf $BG/bg_sniffles.vcf --bg-small $BG/bg_small.vcf --exclude-contig NC_001224.1 --out truth
for f in truth/truth.vcf truth/truth_small.vcf; do bcftools sort -Oz -o $f.gz $f 2>/dev/null && tabix -f -p vcf $f.gz; done
[ -d ref.sdf ] || rtg format -o ref.sdf $R >/dev/null

echo "== align"; date
[ -s mix.bam.bai ] || { minimap2 -ax map-hifi -t $T $R mix.fastq.gz 2>/dev/null | samtools sort -@4 -o mix.bam && samtools index mix.bam; }
[ -s ctrl.bam.bai ] || { rasusa reads -c 100 -g 12.1mb -s 3 -o ctrl.fastq.gz $D/yeast_fcm082/SRR37344461_hifi.fastq.gz 2>/dev/null
  minimap2 -ax map-hifi -t $T $R ctrl.fastq.gz 2>/dev/null | samtools sort -@4 -o ctrl.bam && samtools index ctrl.bam && rm -f ctrl.fastq.gz; }

score_small() {  # vcf label
  for MODE in genotype allele; do
    SQ=""; [ $MODE = allele ] && SQ="--squash-ploidy"
    O=eval_$2_$MODE; rm -rf $O
    rtg vcfeval -b truth/truth_small.vcf.gz -c $1 -t ref.sdf -e truth/include.bed $SQ --output-mode=split -o $O > $O.log 2>&1 \
      || { echo "vcfeval failed: $O"; tail -3 $O.log; continue; }
    for TY in snps indels; do
      tp=$(bcftools view -H -v $TY $O/tp-baseline.vcf.gz | wc -l); fn=$(bcftools view -H -v $TY $O/fn.vcf.gz | wc -l)
      tpc=$(bcftools view -H -v $TY $O/tp.vcf.gz | wc -l);         fp=$(bcftools view -H -v $TY $O/fp.vcf.gz | wc -l)
      awk -v m=$2 -v r=$MODE -v t=$TY -v tp=$tp -v fn=$fn -v tpc=$tpc -v fp=$fp 'BEGIN{
        rec=(tp+fn)?tp/(tp+fn):0; pre=(tpc+fp)?tpc/(tpc+fp):0; f1=(rec+pre)?2*rec*pre/(rec+pre):0;
        printf "RESULT\t%s\t%s\t%s\tTP=%d\tFN=%d\tFP=%d\trecall=%.4f\tprecision=%.4f\tF1=%.4f\n",m,r,t,tp,fn,fp,rec,pre,f1}'
    done
  done
}

echo "== Clair3 diploid"; date
for MODEL in hifi_sequel2 hifi_revio; do
  for S in mix ctrl; do
    [ -s c3_${S}_$MODEL/merge_output.vcf.gz ] || run_clair3.sh --bam_fn=$S.bam --ref_fn=$R --threads=$T --platform=hifi \
      --model_path=$CM/$MODEL --output=c3_${S}_$MODEL --include_all_ctgs > c3_${S}_$MODEL.log 2>&1
  done
  V=c3_mix_$MODEL/merge_output.vcf.gz
  echo "mix calls PASS: $(bcftools view -f PASS -H $V | wc -l)  (het $(bcftools view -f PASS -g het -H $V | wc -l))"
  score_small $V $MODEL
  # negative control: heterozygous PASS calls in the same confident regions of a homozygous diploid
  C=c3_ctrl_$MODEL/merge_output.vcf.gz
  echo "CONTROL\t$MODEL\tFCM082 PASS het calls in truth regions: $(bcftools view -f PASS -g het -R truth/include.bed -H $C 2>/dev/null | wc -l)" \
       "  (hom-alt: $(bcftools view -f PASS -g hom -R truth/include.bed -H $C 2>/dev/null | wc -l))"
done

echo "== SVs"; date
sniffles --all-contigs --input mix.bam --reference $R --vcf sniffles.vcf --threads $T >/dev/null 2>&1
mkdir -p cutesv_tmp; cuteSV mix.bam $R cutesv.vcf cutesv_tmp $CUTESV --genotype -t $T >/dev/null 2>&1
echo "truth SVs: $(bcftools view -H truth/truth.vcf.gz | wc -l)"
for C in sniffles cutesv; do
  bcftools sort -Oz -o $C.sorted.vcf.gz $C.vcf 2>/dev/null && tabix -f -p vcf $C.sorted.vcf.gz
  rm -rf tv_$C
  truvari bench -b truth/truth.vcf.gz -c $C.sorted.vcf.gz -o tv_$C --includebed truth/include.bed --passonly \
    --pctseq 0 --pctsize 0.5 --pctovl 0 --refdist 1000 --sizemin 50 --sizemax 1000000 >tv_$C.log 2>&1 \
    || { echo "truvari failed: $C"; tail -3 tv_$C.log; continue; }
  python3 -c "import json;s=json.load(open('tv_$C/summary.json'));print('SV_RESULT\t$C\tTP={}\tFN={}\tFP={}\trecall={:.3f}\tprecision={:.3f}\tGT_concordance={}'.format(s['TP-base'],s['FN'],s['FP'],s['recall'] or 0,s['precision'] or 0,s.get('gt_concordance')))"
  echo "  called GTs of TPs: $(bcftools query -f '[%GT]\n' tv_$C/tp-comp.vcf.gz 2>/dev/null | sort | uniq -c | tr '\n' ' ')"
  echo "  fn: $(bcftools query -f '%INFO/EVENT ' tv_$C/fn.vcf.gz 2>/dev/null | cut -c1-400)"
done
echo "== done"; date
