
## bedtobam

```shell
bowtie2-build reference.fasta reference
```

```shell
base_path="/public/home/lcq/yuzhengmin/data/keti/scATAC/GSE129785/data/GSE129785_TME/diff_peaks"
hg19_genome="/public/home/lcq/rgzn/yuzhengmin/software/genome/hg19_reference.fa"
hg19_reference=$(dirname "$hg19_genome")/hg19_reference

QUALITY_SCORE="I"

for file_path in "$base_path"/* ; do
  filename=$(basename "$file_path")
  if [[ $filename =~ \.bed$ ]]; then
    filename_id="${filename%.*}"
    output_filename="$base_path"/"$filename_id"
    echo "$filename：Generate fasta file"
    bedtools getfasta -fi "$hg19_genome" -bed "$file_path" -fo "$output_filename".fasta
    echo "$filename：Generate fastq file"
    awk -v qual="$QUALITY_SCORE" ' /^>/ { 
        split($0, chr_start_end, "-");
        split(chr_start_end[1], chr_start, ":");
        printf("@%s%s%s.1", substr(chr_start[1], 2), chr_start[2], chr_start_end[2]);
        printf(" 1 length=%s\n", chr_start_end[2] - chr_start[2]); 
        getline seq; 
        print seq; 
        printf("+\n"); 
        for (i = 1; i <= length(seq); i++) printf("%s", qual);
        print "";
        next; 
    } ' "$output_filename".fasta > "$output_filename"_1.fastq
    awk -v qual="$QUALITY_SCORE" ' /^>/ { 
        split($0, chr_start_end, "-");
        split(chr_start_end[1], chr_start, ":");
        printf("@%s%s%s.2", substr(chr_start[1], 2), chr_start[2], chr_start_end[2]);
        printf(" 2 length=%s\n", chr_start_end[2] - chr_start[2]); 
        getline seq; 
        print seq; 
        printf("+\n"); 
        for (i = 1; i <= length(seq); i++) printf("%s", qual);
        print "";
        next; 
    } ' "$output_filename".fasta > "$output_filename"_2.fastq
    trim_galore -q 20 --phred33 --stringency 3 --length 20 -e 0.1 --paired "$output_filename"_1.fastq "$output_filename"_2.fastq --gzip -o "$base_path"
    echo "$filename：Generate sam file"
    bowtie2 -x "$hg19_reference" -X 2000 -1 "$output_filename"_1_val_1.fq.gz -2 "$output_filename"_2_val_2.fq.gz -S "$output_filename".sam
    echo "$filename：Generate bam file"
    samtools view -bS "$output_filename".sam -o "$output_filename".bam
    samtools view "$output_filename".bam | head
    samtools sort "$output_filename".bam > "$output_filename".sort.bam
    samtools index "$output_filename".sort.bam "$output_filename".sort.bam.bai
  fi
done
```
