# snp包介绍

## 单神经元形态预处理

-   简化神经元形态 `snp_simplifyNeuron`

## 单神经元形态数据计算

-   神经元与神经元之间

    -   计算两个神经元之间的coverage factor `snp_cal_coveragefactor`

    -   计算两个神经元形态的对应关系，基于拓扑结果和物理距离 `snp_align_neurons`

-   单个神经元

    -   轴突：在各靶区的长度和节点数目 `snp_calculateProjections`

    -   树突：计算形态学特征 `snp_calculate_dendrite_feature`

    -   分支：计算分支的等级 `snp_cal_segment_order`

    -   分支点：计算分支的角度 `snp_cal_bifurcation_angle`

## 安装

devtools::install_github("gaole2019/snp")
