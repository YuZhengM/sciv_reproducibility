# H:\keti\topic\comparison_result\GWAS\GSE139369_ELM_sim_6\source\LYMPH.assoc

software_path="/mnt/f/software/liftOver"
base_path="/mnt/h/keti/topic/comparison_result/GWAS/GSE139369_ELM_sim_6"

$software_path/liftOver $base_path/source/CAUSALdb_LC_CA110_4408_gwas.txt $software_path/hg18ToHg19.over.chain.gz $base_path/hg19/CAUSALdb_LC_CA110_4408_gwas.txt $base_path/hg19/hg18_hg19_CAUSALdb_LC_CA110_4408_gwas.txt
$software_path/liftOver $base_path/source/CAUSALdb_LC_CA110_4408_gwas.txt $software_path/hg18ToHg38.over.chain.gz $base_path/hg38/CAUSALdb_LC_CA110_4408_gwas.txt $base_path/hg38/hg18_hg38_CAUSALdb_LC_CA110_4408_gwas.txt
