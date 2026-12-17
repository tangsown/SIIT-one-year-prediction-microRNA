# Availability of data and code for the Fig. 4 analysis

## Data availability

The individual-level clinical and RT-qPCR data used for the Fig. 4 prediction-model analyses are not publicly available because of participant privacy restrictions. Requests for access should be directed to the corresponding author using the contact details provided in the manuscript. Access requires prior approval from the ethics committee of the authors' institution.

The accompanying code includes a generator for an entirely simulated dataset to permit inspection and execution of the computational workflow. The simulated observations do not correspond to study participants and were not generated from participant-level records or fitted study parameters. They cannot be used to reproduce the numerical results reported in the manuscript or to verify the underlying patient data.

## Code availability

The accompanying supplementary code implements Models 1-3, bootstrap optimism correction, two-stage bootstrap confidence intervals for the corrected AUCs, and the Fig. 4 plotting workflow. No individual-level study data or previously fitted study models are included. Generated demonstration outputs are explicitly labelled as simulated.

## Author-facing Chinese check

本说明仅涵盖 Fig. 4 使用的临床及 RT-qPCR 个体数据，不替代其他数据集的数据可用性声明。患者数据因隐私限制不公开；申请者通过稿件中的通讯作者联系，获取须先获得作者所在单位伦理委员会审批。这里没有虚构审批编号、审批时限或已获批准的共享安排。模拟数据只能用于检查代码流程，不能验证真实数据或复现论文的具体 OR、P 值和 AUC。
