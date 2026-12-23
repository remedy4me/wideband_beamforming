# Wideband Beamforming

MATLAB implementations and simulation examples for wideband array signal processing and FIR beamformer design, based on the textbook 《优化阵列信号处理》 by 鄢社峰. The repository is intended for learning, research and numerical reproduction of the textbook's methods.

本仓库主要复现鄢社峰《优化阵列信号处理》中的宽带波束形成及相关 FIR 滤波器设计方法，以第八章内容为主，并包含前置的小数时延滤波器示例。适合阵列信号处理、声学信号处理及凸优化方向的学习和研究。

## Examples / 算法示例

| MATLAB script | Description / 功能 |
| --- | --- |
| `DFTbeamforming.m` | DFT-domain conventional beamforming simulation and time-domain output comparison / DFT 域常规波束形成 |
| `task2_DFT_Fractional_Delay_FIR.m` | Fractional-delay FIR design with different error norms / 小数时延 FIR 滤波器设计 |
| `arbitrary_response_FIR_filter.m` | FIR design for specified magnitude and phase response / 任意频率响应 FIR 滤波器设计 |
| `FIR_wide_cbf_norm_2.m` | Wideband conventional beamforming with an L2-based FIR design / L2 范数宽带 FIR 常规波束形成 |
| `FIR_wide_cbf_norm_mixed.m` | Wideband conventional beamforming with a mixed-norm design / 混合范数宽带 FIR 设计 |
| `wideband_const_beamwidth_FIR_1.m` | Frequency-domain weight optimization and FIR realization of approximately constant beamwidth / 恒定波束宽度设计 |
| `wideband_SL_control_intersuppress_sbs.m` | Wideband sidelobe control and interference suppression / 宽带旁瓣控制与干扰抑制 |

## Requirements / 运行环境

- MATLAB with plotting support. The minimum compatible MATLAB version has not been verified.
- [CVX for MATLAB](https://cvxr.com/cvx/) for the six optimization-based scripts; install it according to the [CVX installation guide](https://cvxr.com/cvx/doc/install.html) and run `cvx_setup` before using the examples.
- Communications Toolbox (`wgn`) and Symbolic Math Toolbox (`syms`) for the existing DFT example.

The MATLAB scripts and their comments are retained in their original form. MATLAB and CVX must be installed separately; they are not included in this repository.

## Quick start / 快速开始

Clone the repository:

```bash
git clone https://github.com/remedy4me/wideband_beamforming.git
cd wideband_beamforming
```

Open the cloned directory in MATLAB and run an example from the Command Window:

```matlab
% After installing CVX and running cvx_setup:
run('FIR_wide_cbf_norm_2.m')
```

Or, with the required toolboxes, run the DFT example without CVX:

```matlab
run('DFTbeamforming.m')
```

Each example is a standalone script with its own parameters. Many scripts clear the MATLAB workspace and close open figures; save your work before running them.

运行后应根据所选脚本观察时域输出、频率响应或波束方向图。各脚本的参数和绘图代码可直接修改用于对比实验。详见 [复现及验证指南](docs/REPRODUCIBILITY.md)。

## Project status / 项目状态

This is an educational and research-oriented collection of simulation examples, not a production-ready beamforming library. Compatibility with the latest MATLAB/CVX versions and numerical agreement with the textbook have not yet been systematically verified.

## References and attribution / 参考资料与署名

- 鄢社峰，《优化阵列信号处理》，第八章及相关前置示例。
- The fractional-delay script retains the original attribution to 詹飞 (2014); the arbitrary-response FIR script retains the attribution to Q！n (2022).
- See [NOTICE.md](NOTICE.md) for third-party attribution and licensing details. Please cite the relevant textbook/reference when using the algorithms in academic work.

## Contributing / 参与贡献

Bug reports, MATLAB/CVX compatibility fixes, numerical verification and documentation improvements are welcome. See [CONTRIBUTING.md](CONTRIBUTING.md).

## License / 开源许可

Original project contributions are made available under the [MIT License](LICENSE). Third-party material retains its original applicable license and attribution; see [NOTICE.md](NOTICE.md). MATLAB, CVX and the referenced textbook are not covered by this repository's license.
