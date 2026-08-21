# GPS L2CL离线验证器

该工具在不改变GNSS-SDR现有CM接收链的前提下，利用CM跟踪dump辅助完成GPS L2CL检测。

当前实现包括：

- IS-GPS-200的CM/CL初态，支持PRN 1～63和159～210；
- 27位右移Galois LFSR和完整767250码片CL生成；
- 将CL划分为75个与20 ms CM周期对齐的候选分段；
- 读取10 MHz little-endian complex float32 I/Q；
- 读取当前GNSS-SDR的108字节DLL/PLL跟踪dump；
- 复用CM的码周期边界、Doppler和码速率；
- 自动确定CM/CL物理slot和小数采样边界；
- 对75个CL候选分段和可配置的细码片偏移进行相关；
- 按时间连续推进CL分段，输出逐20 ms的CL连续性结果。

## 1. 标准码自检

在Ubuntu的GNSS-SDR仓库目录运行：

```bash
python3 utils/python/gps_l2cl_offline.py self-test \
  --prn 1 10 \
  --reference-matlab /home/hzt/gnss-sdr-work/windows-transfer/GPS_L2C_reference/gpsL2CCodes.m
```

自检会生成PRN1和PRN10的完整CM/CL周期，打印可复核的SHA-256，并比较MATLAB文件中的全部115组CM和115组CL初态。

完整Python测试：

```bash
python3 -m unittest discover -s utils/python/tests -v
```

## 2. 分析一份I/Q

下面以Bad03的PRN28为例：

```bash
python3 utils/python/gps_l2cl_offline.py analyze \
  --iq /home/hzt/gnss-sdr-work/windows-transfer/GPS_L2_IQ/GPS_L2_IQ_Bad03.iq \
  --tracking /home/hzt/gnss-sdr-work/windows-transfer/GPS_L2_IQ/analysis/cm_single_prn28/bad03/tracking_ch_0.dat \
  --prn 28 \
  --sample-rate 10000000 \
  --epochs 75 \
  --output-dir /home/hzt/gnss-sdr-work/windows-transfer/GPS_L2_IQ/analysis/cl_prn28/bad03_fullcycle
```

`--epochs 75`正好覆盖一个1.5秒CL周期。工具退出码为0表示达到当前CL检测门限，退出码2表示没有达到门限；退出码2不是程序错误，需要结合CM分数和跟踪是否稳定判断。

## 3. 输出文件

- `cl_summary.json`：CM slot校准、CL捕获峰、次峰、峰值比和连续性摘要；
- `cl_tracking_epochs.csv`：每个20 ms块的预期CL分段、Prompt分数、候选中位数、细码片偏移及CM分数；
- `cl_segment_candidates.csv`：全部75个分段和细码片偏移的累计分数。

主要指标：

- `segment_at_reference_epoch`：所选第一个20 ms块对应的CL分段编号；
- `fine_chip_offset`：相对CM边界的整数CL码片细偏移；
- `peak_ratio`：最佳分段累计分数与第二分段累计分数之比；
- `cl_prompt_to_median`：正确候选与所有候选中位数之比；
- `fine_offset_stability_fraction`：逐块最佳细偏移保持一致的比例。

## 4. 当前边界

这里的“跟踪”是离线逐20 ms连续性跟踪，不是已经注册进GNSS-SDR Block Factory的实时DLL/PLL跟踪适配器。

没有有效CNAV TOW时，工具可以证明CL码存在、码型匹配、75段推进连续以及CM/CL slot关系，但不能判断捕获到的CL分段是否与GPS绝对时间一致。不同采集文件的分段编号不能在没有TOW的情况下直接比较。

