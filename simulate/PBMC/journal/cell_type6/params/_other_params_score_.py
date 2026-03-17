"""
The results of different algorithm parameters.
run _params_.py
"""
#
# trait_info_loop5 = pd.read_excel(trait_anno_file, sheet_name="Loop5")
# trait_info_loop5["id"] = trait_info_loop5["f_trait_abbr"].astype(str) + ", " + trait_info_loop5["f_author"].astype(str)
#
# params_all_data_list = []
#
# k_array = np.array(range(10, 101, 5))
# or_k_array = np.array(range(0, 51, 5))
# or_k_array[0] = 1
# weight_array = np.array(range(0, 11)) / 10
#
# k_or_k_weight_array = []
#
# for _k_ in k_array:
#     for _or_k_ in or_k_array:
#         for _weight_ in weight_array:
#             k_or_k_weight_array.append(f"{_k_}_{_or_k_}_{_weight_}")
#
# smknn_data = form_params_file(k_or_k_weight_array, "smknn", trait_info_loop5)
# params_all_data_list.append(smknn_data)
#
# max_epochs_array = np.array(range(0, 101, 10))
# max_epochs_array[0] = 1
# max_epochs_data = form_params_file(max_epochs_array, "max_epochs", trait_info_loop5)
# params_all_data_list.append(max_epochs_data)
#
# early_stopping_patience_array = np.array(range(2, 51, 4))
# early_stopping_patience_data = form_params_file(early_stopping_patience_array, "early_stopping_patience", trait_info_loop5)
# params_all_data_list.append(early_stopping_patience_data)
#
# resolution_array = np.array(range(1, 21)) / 10
# resolution_data = form_params_file(resolution_array, "resolution", trait_info_loop5)
# params_all_data_list.append(resolution_data)
#
# k_array = np.array(range(10, 51, 5))
# k_data = form_params_file(k_array, "k", trait_info_loop5)
# params_all_data_list.append(k_data)
#
# or_k_array = np.array(range(0, 31, 5))
# or_k_array[0] = 1
# or_k_data = form_params_file(or_k_array, "or_k", trait_info_loop5)
# params_all_data_list.append(or_k_data)
#
# weight_array = np.array(range(0, 10)) / 10
# weight_data = form_params_file(weight_array, "weight", trait_info_loop5)
# params_all_data_list.append(weight_data)
#
# epsilon_array = [0.1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
# epsilon_data = form_params_file(epsilon_array, "epsilon", trait_info_loop5)
# params_all_data_list.append(epsilon_data)
#
# gamma_array = [0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.07, 0.08, 0.09, 0.10, 0.11, 0.12, 0.13, 0.14, 0.15]
# gamma_data = form_params_file(gamma_array, "gamma", trait_info_loop5)
# params_all_data_list.append(gamma_data)
#
# # params_all_data_list = [pd.read_table(f"{base_path}_max_epochs/data/trait_score_max_epochs.txt"),
# #                         pd.read_table(f"{base_path}_early_stopping_patience/data/trait_score_early_stopping_patience.txt"),
# #                         pd.read_table(f"{base_path}_resolution/data/trait_score_resolution.txt"),
# #                         pd.read_table(f"{base_path}_k/data/trait_score_k.txt"),
# #                         pd.read_table(f"{base_path}_or_k/data/trait_score_or_k.txt"),
# #                         pd.read_table(f"{base_path}_weight/data/trait_score_weight.txt"),
# #                         pd.read_table(f"{base_path}_epsilon/data/trait_score_epsilon.txt"),
# #                         pd.read_table(f"{base_path}_gamma/data/trait_score_gamma.txt")]
#
# params_all_data = pd.concat(params_all_data_list, axis=0)
# params_all_data.to_csv(f"{base_path}/data/trait_score_params.txt", sep="\t", index=False, encoding="utf-8", lineterminator="\n")
