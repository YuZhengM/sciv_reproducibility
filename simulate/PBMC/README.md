# scATAC-seq data simulation

## 1. Raw data download

> Use GSE139369 data to run software `simATAC` to simulate scATAC-seq data,
> and download the data from [https://github.com/GreenleafLab/MPAL-Single-Cell-2019](https://github.com/GreenleafLab/MPAL-Single-Cell-2019)


```shell
>>> import sciv
>>>
>>> adata = sciv.fl.read_h5ad("/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_2/data/trs_method_score_group.h5ad")
2026-08-24 17:57:56 86305213fd0c SCIV_file_read[26] INFO Reading AnnData file: /public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_2/data/trs_method_score_group.h5ad
>>> adata
AnnData object with n_obs × n_vars = 86 × 14
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'labels', 'seed_cell_threshold', 'seed_cell_threshold_nw'
    var: 'sub_label', 'label'
    layers: 'max', 'median', 'min', 'sum'
>>>
>>> adata = sciv.fl.read_h5ad("/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_3/data/trs_method_score_group.h5ad")
2026-08-24 18:01:01 86305213fd0c SCIV_file_read[26] INFO Reading AnnData file: /public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_3/data/trs_method_score_group.h5ad
>>> adata
AnnData object with n_obs × n_vars = 208 × 14
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'labels', 'seed_cell_threshold', 'seed_cell_threshold_nw'
    var: 'sub_label', 'label'
    layers: 'max', 'median', 'min', 'sum'
>>>
>>> adata = sciv.fl.read_h5ad("/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_4/data/trs_method_score_group.h5ad")
2026-08-24 18:01:07 86305213fd0c SCIV_file_read[26] INFO Reading AnnData file: /public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_4/data/trs_method_score_group.h5ad
>>> adata
AnnData object with n_obs × n_vars = 281 × 14
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'labels', 'seed_cell_threshold', 'seed_cell_threshold_nw'
    var: 'sub_label', 'label'
    layers: 'max', 'median', 'min', 'sum'
>>>
>>> adata = sciv.fl.read_h5ad("/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_5/data/trs_method_score_group.h5ad")
2026-08-24 18:01:13 86305213fd0c SCIV_file_read[26] INFO Reading AnnData file: /public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_5/data/trs_method_score_group.h5ad
>>> adata
AnnData object with n_obs × n_vars = 403 × 14
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'labels', 'seed_cell_threshold', 'seed_cell_threshold_nw'
    var: 'sub_label', 'label'
    layers: 'max', 'median', 'min', 'sum'
>>>
>>>
>>> adata = sciv.fl.read_h5ad("/public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score_group.h5ad")
2026-08-24 18:01:31 86305213fd0c SCIV_file_read[26] INFO Reading AnnData file: /public/home/lcq/yuzhengmin/data/keti/topic/result/GSE139369_ELM_sim_6/noise_0/data/trs_method_score_group.h5ad
>>> adata
AnnData object with n_obs × n_vars = 423 × 14
    obs: 'id', 'pp_sum', 'pp_mean', 'count', 'labels', 'seed_cell_threshold', 'seed_cell_threshold_nw'
    var: 'sub_label', 'label'
    layers: 'max', 'median', 'min', 'sum'
>>>

```

