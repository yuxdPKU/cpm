#runs=( 79510 79512 79514 79516 )
#types=(
#	'CPM_Data_Reco_allcorr_USEMMSfalse'
#	'CPM_Data_Reco_allcorr_USEMMStrue'
#	'CPM_Data_Reco_nocorr_USEMMSfalse'
#	'CPM_Data_Reco_nocorr_USEMMStrue'
#	'CPM_Data_Reco_static_USEMMSfalse'
#	'CPM_Data_Reco_static_USEMMStrue'
#)
#
#runs=( 79516 )
#types=(
#	'CPM_data_reco_FITacts_USEMMStrue'
#	'CPM_data_reco_FITacts_USEMMSfalse'
#)
runs=( 29 )
types=(
#	'CPM_Sim_Reco_TruthSeedingFitting_DISTORTIONINPUTtrue'
#	'CPM_Sim_Reco_TruthSeedingFitting_DISTORTIONINPUTfalse'
#	'CPM_Sim_Reco_CA_Acts_DISTORTIONINPUTtrue'
#	'CPM_Sim_Reco_CA_Acts_DISTORTIONINPUTfalse'
#	'CPM_Sim_Reco_CA_Acts_legacyExtra_DISTORTIONINPUTtrue'
#	'CPM_Sim_Reco_CA_Acts_legacyExtra_DISTORTIONINPUTfalse'
#	'CPM_Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTtrue'
#	'CPM_Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTfalse'
#	'CPM_Sim_Reco_CA_Acts_legacyExtra_SiTpot_DISTORTIONINPUTtrue'
#	'CPM_Sim_Reco_CA_Acts_legacyExtra_SiTpot_DISTORTIONINPUTfalse'
       'CPM_Sim_Reco_CA_Acts_SiTpot_DISTORTIONINPUTtrue_ApplyCorr'
)
echo nruns ${#runs[@]}
echo ntypes ${#types[@]}
for ((k=0; k<${#runs[@]}; k++))
do
  for ((j=0; j<${#types[@]}; j++))
  do
    echo run ${runs[$k]} ${types[$j]}
    find /sphenix/u/xyu3/workarea/cpm/root/Reconstructed/${runs[$k]} \
      -maxdepth 1 \
      -name "${types[$j]}_${runs[$k]}-[0-9]*_CPMVoxelContainer.root" \
      -print | sort -V > ./list/list_run${runs[$k]}_${types[$j]}.txt
  done
done
#
#find /sphenix/u/xyu3/workarea/cpm/root/Reconstructed/29 \
#  -maxdepth 1 \
#  -name 'CPM_sim_reco_acts_29-*.root_CPMVoxelContainer.root' \
#  -print | sort -V > list_CPM_run29_sim_acts.txt
#
#find /sphenix/u/xyu3/workarea/cpm/root/Reconstructed/29 \
#  -maxdepth 1 \
#  -name 'CPM_sim_reco_genfit_29-*.root_CPMVoxelContainer.root' \
#  -print | sort -V > list_CPM_run29_sim_genfit.txt
#
#find /sphenix/u/xyu3/workarea/cpm/root/Reconstructed/29 \
#  -maxdepth 1 \
#  -name 'CPM_sim_reco_truth_29-*.root_CPMVoxelContainer.root' \
#  -print | sort -V > list_CPM_run29_sim_truth.txt
#
#find /sphenix/u/xyu3/workarea/cpm/root/Reconstructed/29 \
#  -maxdepth 1 \
#  -name 'CPM_sim_reco_truth_withdistortion_29-*.root_CPMVoxelContainer.root' \
#  -print | sort -V > list_CPM_run29_sim_truth_withdistortion.txt
#
#
#if list has already generated, use following command
#sort -V -o run79516list.txt run79516list.txt
