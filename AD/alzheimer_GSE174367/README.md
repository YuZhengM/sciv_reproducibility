

## bedtobam

```shell
cat /public/home/lcq/rgzn/yuzhengmin/keti/scATAC/GSE174367/data/GSE174367_AD/meta/peaks.bed \
    | awk '{x++; printf "%s\tread%d\n",$0,x}' \
    | bedtools bedtobam -g /public/home/lcq/rgzn/yuzhengmin/keti/project_code/sciv_reproducibility/scATAC/genome/data/human_hg38_chr_size.txt -i \
    > /public/home/lcq/rgzn/yuzhengmin/keti/topic/comparison_result/scATAC/GSE174367/peaks.bam
```


