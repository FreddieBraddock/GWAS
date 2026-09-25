# aim: call genotypes of KC cases from Nov 2024: BRA14396_UKB_2024
# date: 15/04/2025

BATCH1=/media/pontikos_nas2/FreddieBraddock/GWAS/Sequence_data_Nov2024
BASE=/media/pontikos_nas2/FreddieBraddock/GWAS/gwas_2025/axiom_genotype_calling
RUN_DIR=${BASE}/output
BIN=/home/fbraddock/neuromancer/bin/apt_2.12.0_linux_64_x86_binaries/bin
LIB=${BASE}/library/TFS-Assets_LSG_Support-Files_Axiom_UKB_WCSG_Analysis.r5

# downloading binary files from 
# https://downloads.thermofisher.com/APT/APT_2.12.0/apt_2.12.0_linux_64_x86_binaries.zip
# wget -P /home/fbraddock/neuromancer/bin/apt_2.12.0_linux_64_x86_binaries https://downloads.thermofisher.com/APT/APT_2.12.0/apt_2.12.0_linux_64_x86_binaries.zip
# unzip apt_2.12.0_linux_64_x86_binaries.zip
# downloading the library files from
# https://www.thermofisher.com/order/catalog/product/sec/assets?url=TFS-Assets/LSG/Support-Files/Axiom_UKB_WCSG_Analysis.r5.zip
# dowloaded the library files by signing into themofisher and then loading the link above, manually dragged the downloaded zip file from chrome to visual code and place in /home/fbraddock/neuromancer/bin/apt_2.11.6_linux_64_x86_binaries 
# unzipped the file
#unzip TFS-Assets_LSG_Support-Files_Axiom_UKB_WCSG_Analysis.r5\ \(2\).zip

#Create directories for output
mkdir -p $RUN_DIR/{step1_grouped_samples,step2_dqc,step3_filtered_dqc,step4_sample_qc,step5_filtered_sample_qc,step6_plate_qc,step7_genotyping,step8_classification}

# 1 Group sampes
echo "***Creating input cel list: 1/8***"
(echo cel_files; ls -1 ${BATCH1}/Plate_3/*.CEL; ls -1 ${BATCH1}/Plate_4/*.CEL ) > ${RUN_DIR}/step1_grouped_samples/cel_list1.txt

# 2 Generate the sample "DQC" values
echo "***Generating DQC values: 2/8***"

#make binaries executable if not done so already 
chmod +x ${BIN}/*

#Run apt-geno-qc-axiom binary
${BIN}/apt-geno-qc-axiom \
--analysis-files-path ${LIB} \
--arg-file ${LIB}/Axiom_UKB_WCSG.r5.apt-geno-qc.AxiomQC1.xml \
--cel-files ${RUN_DIR}/step1_grouped_samples/cel_list1.txt \
--out-file ${RUN_DIR}/step2_dqc/apt-geno-qc.txt \
--log-file ${RUN_DIR}/step2_dqc/apt-geno-qc.log

# Run took approximately:  Runtime: 17 mins 44 secs.

# 3 filter samples based on DQC value
echo "***Filtering samples based on DQC values: 3/8***"

# finding the index of the header value "axiom_dishqc_DQC"
DQC_header=$(grep -v "^#" ${RUN_DIR}/step2_dqc/apt-geno-qc.txt | sed -n $'1s/[\t]/\\\n/gp' | grep -nx "axiom_dishqc_DQC" | cut -d: -f 1)

# add a test if field 18 is indeed "axiom_dishqc_DQC"
# add a line how many samples were removed

grep -v "^#" ${RUN_DIR}/step2_dqc/apt-geno-qc.txt | awk '$18>0.82 {print $1}' > ${RUN_DIR}/step3_filtered_dqc/passing_cel_ids.txt

grep -f ${RUN_DIR}/step3_filtered_dqc/passing_cel_ids.txt ${RUN_DIR}/step1_grouped_samples/cel_list1.txt > ${RUN_DIR}/step3_filtered_dqc/cel_list2.txt

# 1603 samples passed from 1628

# 4 Generate sample QC call rates
echo "***Generating QC call rates per sample: 4/8***"


#Run apt-genotype-axiom binary 
${BIN}/apt-genotype-axiom \
--log-file ${RUN_DIR}/step4_sample_qc/apt-genotype-axiom.log \
--arg-file ${LIB}/Axiom_UKB_WCSG_GenericPriors_Step1.r5.apt-genotype-axiom.AxiomGT1.apt2.xml \
--analysis-files-path ${LIB} \
--out-dir /home/fbraddock/axiom \
--dual-channel-normalization true \
--table-output false \
--cel-files ${RUN_DIR}/step3_filtered_dqc/cel_list2.txt

#WARNING   ModelFileFormatVer is not found in file /media/pontikos_nas2/FreddieBraddock/GWAS/gwas_2025/axiom_genotype_calling/library/TFS-Assets_LSG_Support-Files_Axiom_UKB_WCSG_Analysis.r5/Axiom_UKB_WCSG.r5.generic_prior.txt  MsgCount: 1
# outdir wasn't accepted on NAS so added `/home/fbraddock/axiom` and then copied over to ${RUN_DIR}/step4_sample_qc
mv /home/fbraddock/axiom/AxiomGT1.report.txt ${RUN_DIR}/step4_sample_qc/


# 5 QC the samples in R: call_rate >= 0.97 -> all
echo "Filtering samples based on QC call rates: 5/8"

# finding the index of the header value "call_rate"
call_rate_header=$(grep -v "^#" ${RUN_DIR}/step4_sample_qc/AxiomGT1.report.txt | sed -n $'1s/[\t]/\\\n/gp' | grep -nx "call_rate" | cut -d: -f 1)

echo $call_rate_header

grep -v "^#" ${RUN_DIR}/step4_sample_qc/AxiomGT1.report.txt | awk '$3>0.97 {print $1}' >  ${RUN_DIR}/step5_filtered_sample_qc/passing_cel_ids3.txt

grep -f  ${RUN_DIR}/step5_filtered_sample_qc/passing_cel_ids3.txt ${RUN_DIR}/step1_grouped_samples/cel_list1.txt >  ${RUN_DIR}/step5_filtered_sample_qc/cel_list3.txt

# 6 calculating the basic plate QC metrics in R: it is 100% for plate 1
echo "Generating QC metrics per plate: 6/8"

# is it greater than 98.5?

awk -F'\t' '{sum[$21]+=$4; count[$21]++} END {for (plate in sum) print plate, sum[plate]/count[plate]}' ${RUN_DIR}/step4_sample_qc/AxiomGT1.report.txt | sort -k2 -nr > ${RUN_DIR}/step6_plate_qc/qc_mean_per_plate2.txt

# average QC rate is above 98.5% per plate -> all samples pass 5504844509664080726265(plate4) 99.7105; 5504844509663080726274(plate3) 99.6732

# 7  Genotype passing samples and plates
echo "Genotyping passing samples: 7/8"


${BIN}/apt-genotype-axiom \
--log-file  /home/fbraddock/axiom/step7/apt-genotype-axiom.log \
--arg-file ${LIB}/Axiom_UKB_WCSG_GenericPriors_Step2.r5.apt-genotype-axiom.AxiomGT1.apt2.xml \
--analysis-files-path ${LIB} \
--out-dir /home/fbraddock/axiom/step7 \
--dual-channel-normalization true \
--allele-summaries true \
--genotyping-node:snp-posteriors-output true \
--batch-folder /home/fbraddock/axiom/step7/suitefiles \
--cel-files ${RUN_DIR}/step5_filtered_sample_qc/cel_list3.txt \
--write-models \
--summaries

# it gives the calls for each probeset: 0,1,2
# Runtime: 44 mins 2 secs.

# copied the output into RUN_DIR
mv /home/fbraddock/axiom/step7/* ${RUN_DIR}/step7_genotyping/
        
# 8A run ps-metrics: SNP QC metrics
echo "Genotyping QC metrics of snps: 8A/8"

${BIN}/ps-metrics \
--posterior-file ${RUN_DIR}/step7_genotyping/AxiomGT1.snp-posteriors.txt \
--call-file  ${RUN_DIR}/step7_genotyping/AxiomGT1.calls.txt \
--summary-file  ${RUN_DIR}/step7_genotyping/AxiomGT1.summary.txt \
--metrics-file  ${RUN_DIR}/step8_classification/metrics.txt 

# the metrics-file is the output!

# there is no SNPpolisher folder?

# # don't have these files?
# # --multi-posterior-file <BASEDIR>/step2/AxiomGT1.snp-posteriors.multi.txt \
# # --multi-metrics-file <BASEDIR>/SNPolisher/metrics.multi.txt \

# # 8B classify snps
echo "Classifying snps: 8B/8"

${BIN}/ps-classification \
--species-type human \
--metrics-file /${RUN_DIR}/step8_classification/metrics.txt \
--output-dir ${RUN_DIR}/step8_classification \
--ps2snp-file ${LIB}/Axiom_UKB_WCSG.r5.ps2snp_map.ps







