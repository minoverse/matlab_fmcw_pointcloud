# FMCW MIMO Radar Signal Processing

MATLAB 기반 2 TX × 4 RX FMCW MIMO Radar DSP 파이프라인 구현 및
TDMA, DDMA, DDMA+SCF 송신 방식별 Point Cloud 생성과 정량적 성능 비교.

[System Architecture](../../docs/mimo-architecture.md) ·
[Simulation Results](../../output/mimo/phase5/final/) ·
[Statistical Analysis](../../output/mimo/phase5/final/paired.csv) ·
[Main Repository](../../README.md)

## 1. Project Overview

### Objectives

- FMCW MIMO Radar 신호 모델링 및 Synthetic ADC 생성
- TX Multiplexing 방식별 Virtual Channel 복원
- Range-Doppler Processing, CFAR, AoA 기반 3D Point Cloud 생성
- 검출 성능, 추정 정확도, 표적 분리 성능 및 송신 에너지 Trade-off 분석

## 현재 프로젝트

### [FMCW MIMO Radar Signal Processing](src/mimo/README.md)

2 TX × 4 RX Virtual Array 기반 TDMA, DDMA, DDMA+SCF 송신 방식 비교.

- Synthetic ADC → Range-Doppler → CFAR → AoA → 3D Point Cloud
- 51개 실험 조건, 10,752회 Pipeline 실행
- 검출 성능, 거리·속도 분리 성능 및 송신 에너지 Trade-off 분석

[Project README](src/mimo/README.md) ·
[System Architecture](docs/mimo-architecture.md) ·
[Experimental Results](output/mimo/phase5/final/)

---

### Performance Summary

**51 Scenarios · 10,752 Pipeline Executions · Synthetic ADC**

동일 총 송신 에너지 및 전체 대역폭 조건.

| Metric | TDMA | DDMA | DDMA+SCF |
|---|---:|---:|---:|
| Chirp Bandwidth | 1 GHz | 1 GHz | 500 MHz |
| Total Bandwidth | 1 GHz | 1 GHz | 1 GHz |
| Baseline Detection | 60/60 | 60/60 | 60/60 |
| Detection at −40 dB | 71% | 67% | 31% |
| SNR @ 90% Detection | −39.05 dB | −38.88 dB | −37.39 dB |
| Range Separation | 0.30 m | 0.30 m | 0.60 m |
| Velocity Separation | 1.2 m/s | 1.2 m/s | 2.7 m/s |
| Baseline Velocity RMSE | 0.0345 m/s | 0.0345 m/s | 0.0345 m/s |
| Baseline Azimuth RMSE | 0.308° | 0.308° | 0.308° |
| Baseline Elevation RMSE | 0.094° | 0.094° | 0.094° |

Range / Velocity Separation은 시험 구간 내 최초 100/100 분리 성공 간격.

## 2. Radar Configuration

| Parameter | Value |
|---|---:|
| Reference Carrier Frequency | 77 GHz |
| Total Bandwidth | 1 GHz |
| Sampling Frequency | 40 MHz |
| Chirp Duration | 50 μs |
| Samples per Chirp | 2,000 |
| Chirps per Frame | 64 |
| Frame Duration | 3.2 ms |
| TX × RX | 2 × 4 |
| Virtual Array | 4 × 2 |
| Antenna Spacing | λ/2 |
| Angle FFT | 128 × 128 |
| Target Pfa | 10⁻⁵ |

## 3. System Architecture

### Waveform Processing

| Method | Transmission | Signal Processing |
|---|---|---|
| TDMA | TX 교대 송신 | Time Slot Separation, Doppler Phase Compensation |
| DDMA | 동시 송신, 180° Phase Coding | Doppler Band Separation, Channel Alignment |
| DDMA+SCF | 동시 송신, 2 × 500 MHz Frequency Blocks | Block-wise Processing, Noncoherent Detection, Coherent Refinement |

### Two-Stage Processing

| Stage | Processing |
|---|---|
| Stage 1 | Range FFT, Doppler FFT, TX Separation |
| Detection | Channel Power Accumulation, 2D CA-CFAR, Peak Grouping |
| Stage 2 | Local DFT, Phase Compensation, Range-Velocity Refinement |
| Angle Estimation | Virtual Array Reconstruction, 2D Angle FFT |
| Output | 3D Point Cloud, Ground Truth Matching |

### Data Dimensions

| Data | Dimensions |
|---|---|
| Complex ADC Cube | 2000 × 4 × 64 |
| Virtual Channels | 8 |
| Detection Power Map | 1000 × 32 |
| Local Refinement Grid | 5 × 9 |
| Complex Snapshot | 8 × 1 |
| Angle Spectrum | 128 × 128 |

[Detailed System Architecture](../../docs/mimo-architecture.md)

## 4. Experimental Results

### 4.1 Detection Probability

![Detection Probability](../../output/mimo/phase5/final/5B_curve.png)

- Input SNR Sweep −46 ~ −34 dB
- SNR별 100회 Monte Carlo
- Wilson 95% Confidence Interval
- 동일 총 송신 에너지 및 잡음 실현 적용
- 단위 진폭 신호 기준 ADC 샘플당 입력 SNR

| Mode | SNR @ 90% Detection |
|---|---:|
| TDMA | −39.05 dB |
| DDMA | −38.88 dB |
| DDMA+SCF | −37.39 dB |

**주요 결과**

- TDMA와 DDMA의 유사한 검출 성능
- DDMA+SCF의 Chirp당 대역폭 50% 감소
- DDMA 대비 DDMA+SCF의 90% 검출 요구 SNR 약 1.49 dB 증가

### 4.2 Transmission Power Comparison

입력 SNR −40 dB, 전력 조건별 30회 시험.

| Power Condition | TDMA | DDMA | DDMA+SCF |
|---|---:|---:|---:|
| Equal Total Energy | 80% | 70% | 36.7% |
| Equal Per-TX Power | 80% | 100% | 100% |

- TX당 동일 전력 조건에서 DDMA 계열의 총 송신 에너지 2배
- 동시 송신에 따른 +3.01 dB 에너지 증가
- 송신 에너지 정규화에 따른 검출 성능 차이 확인

### 4.3 Range and Velocity Separation

| Range Separation | Velocity Separation |
|---|---|
| ![Range](../../output/mimo/phase5/final/5E_curve.png) | ![Velocity](../../output/mimo/phase5/final/5F_curve.png) |

| Test | Range Separation | Velocity Separation |
|---|---|---|
| Fixed Condition | 동일 속도 | 동일 거리 30 m |
| Sweep Range | 0.15 ~ 0.90 m | 0.6 ~ 3.6 m/s |
| Trials | 100 | 100 |
| TDMA | 0.30 m | 1.2 m/s |
| DDMA | 0.30 m | 1.2 m/s |
| DDMA+SCF | 0.60 m | 2.7 m/s |

**분리 성공 기준**

- 서로 다른 두 검출점과 Ground Truth의 일대일 매칭
- 정밀화 후 거리 및 속도 오차 허용 범위 충족
- 시험 대상 축에서 서로 다른 추정값 확보
- 비매칭 Peak 별도 집계

### 4.4 Point Cloud Generation

![Point Cloud](../../output/mimo/phase5/final/01_cloud.png)

| Target | Range | Velocity | Azimuth | Elevation |
|---|---:|---:|---:|---:|
| Target 1 | 30 m | +3 m/s | 15° | 10° |
| Target 2 | 45 m | −2 m/s | −20° | −8° |

- Baseline 30프레임 검증
- 세 방식 모두 60/60 Ground Truth Matching
- Cartesian Coordinate Conversion
- Range, Radial Velocity, Azimuth, Elevation 출력

[TDMA Point Cloud](../../output/mimo/phase5/final/base_TDMA.csv) ·
[DDMA Point Cloud](../../output/mimo/phase5/final/base_DDMA.csv) ·
[DDMA+SCF Point Cloud](../../output/mimo/phase5/final/base_DDMA+SCF.csv)

### 4.5 Estimation Accuracy

![RMSE](../../output/mimo/phase5/final/03_rmse.png)

| Metric | Stage 1 | Stage 2 |
|---|---:|---:|
| Range RMSE | 0 m | 0 m |
| Velocity RMSE | 0.1267 m/s | 0.0345 m/s |

- Baseline 속도 RMSE 약 72.7% 감소
- 기준 표적의 Range FFT 격자 정렬로 거리 RMSE 0
- 세 방식 동일한 Local Refinement Grid 적용

<details>
<summary>추가 실험 및 검증 결과</summary>

### Range-Velocity Coupling

![Range Velocity Bias](../../output/mimo/phase5/final/06_bias.png)

- Velocity Sweep −5 ~ +5 m/s
- On-grid 및 Off-grid 단일 표적 검증
- SCF Off-grid 정지 표적에서 −0.1522 m/s 속도 편향 관측

### Unmatched Peaks

![Unmatched Peaks](../../output/mimo/phase5/final/07_extra.png)

| Mode | Baseline Unmatched Peaks / Frame |
|---|---:|
| TDMA | 0.267 |
| DDMA | 0.100 |
| DDMA+SCF | 0.100 |

비매칭 Peak와 Noise-only CFAR Pfa 별도 평가.

### CFAR Calibration

모드별 Calibration 500프레임 및 독립 Validation 500프레임.

| Mode | Alpha | Measured Pfa | Validation CUTs |
|---|---:|---:|---:|
| TDMA | 3.29141 | 1.215 × 10⁻⁵ | 10,780,000 |
| DDMA | 3.32134 | 1.178 × 10⁻⁵ | 10,780,000 |
| DDMA+SCF | 2.42501 | 9.555 × 10⁻⁶ | 10,780,000 |

### Doppler Ambiguity Resolution

Phase 3B의 별도 4-band DDMA 실험.

- 2 Active Bands + 2 Empty Bands
- 90° Phase Increment
- 16-bin Doppler Offset
- 단일 표적 속도 복원 및 다중 표적 충돌 검증

| Input SNR | Hits | Success Rate |
|---|---:|---:|
| 20 dB | 90/90 | 100% |
| −25 dB | 90/90 | 100% |
| −35 dB | 90/90 | 100% |
| −40 dB | 57/90 | 63.33% |

[Velocity Sweep](../../output/mimo/phase3b/velocity.csv) ·
[SNR Sweep](../../output/mimo/phase3b/snr_sweep.csv) ·
[Collision Test](../../output/mimo/phase3b/collision.csv)

### Statistical Validation

- One-to-One Ground Truth Matching
- Wilson 95% Confidence Interval
- Paired Bootstrap 1,000회
- 공통 검출 표적 기반 RMSE 차이 분석

입력 SNR −40 dB, 100회 시험 기준.

| Comparison | Detection Rate Difference | 95% CI |
|---|---:|---:|
| DDMA − TDMA | −4%p | −17 ~ +8%p |
| DDMA+SCF − TDMA | −40%p | −52 ~ −28%p |
| DDMA+SCF − DDMA | −36%p | −49 ~ −23%p |

[Summary](../../output/mimo/phase5/final/summary.csv) ·
[Paired Comparison](../../output/mimo/phase5/final/paired.csv) ·
[SNR90](../../output/mimo/phase5/final/snr90.csv)

</details>

## 5. Engineering Trade-offs

| Method | Advantages | Limitations |
|---|---|---|
| TDMA | 단순한 TX 분리 | Doppler 위상 보상, 비모호 속도 제한 |
| DDMA | 동시 송신, 송신 전력 활용 | Doppler 대역 중첩, 속도 모호성 |
| DDMA+SCF | Chirp당 대역폭 50% 감소 | 현재 구현의 검출 감도 및 표적 분리 성능 저하 |

### 주요 기술적 고려사항

- 송신 에너지 정규화와 검출 성능
- Doppler Ambiguity 및 TX Separation
- Instantaneous Bandwidth와 Range Resolution
- Coherent Integration Time과 Velocity Resolution
- Phase Coherence 및 Range-Velocity Coupling
- 추정 정밀도와 다중 표적 분리 성능의 구분

## 6. Implementation Structure

| Directory | Description |
|---|---|
| [config/](config/) | Radar Configuration, Scene, Virtual Array |
| [waveform/](waveform/) | TX Schedule, Phase Coding, SCF |
| [simulation/](simulation/) | Synthetic ADC Generation |
| [processing/](processing/) | Range-Doppler Processing, Refinement |
| [detection/](detection/) | CFAR Detection |
| [angle/](angle/) | Angle of Arrival Estimation |
| [tests/mimo/](../../tests/mimo/) | Calibration, Regression, Monte Carlo |
| [output/mimo/](../../output/mimo/) | CSV, Figures, Validation Results |

### Pipeline Entry Points

| File | Description |
|---|---|
| [run_mimo_pipeline.m](../../run_mimo_pipeline.m) | TDMA / DDMA Baseline |
| [run_refined_mimo.m](../../run_refined_mimo.m) | Common Two-Stage Pipeline |
| [run_mimo_comparison.m](../../tests/mimo/run_mimo_comparison.m) | Monte Carlo Simulation |
| [analyze_mimo_comparison.m](../../tests/mimo/analyze_mimo_comparison.m) | Statistical Analysis |
| [plot_mimo_comparison.m](../../tests/mimo/plot_mimo_comparison.m) | Visualization |

설정, 파형 생성, 신호처리, 검출 및 검증 모듈 분리.

기존 Dense/Sparse Pipeline과 독립적인 MIMO 확장 구조.

## 7. MATLAB Execution

저장소 루트에서 실행.

```matlab
addpath(genpath("src"))
addpath(genpath("tests"))
rehash

% Phase 1 - ADC and Virtual Array
run_mimo_phase1_tests("output/mimo/golden_v0a_seed42.mat");

% Phase 2 - TDMA
[~,calTDMA] = run_mimo_phase2_tests();

% Phase 3 - DDMA
[~,calDDMA] = run_mimo_phase3_tests();

% Phase 3B - Doppler Ambiguity Resolution
run_mimo_phase3b_tests();
run_mimo_phase3b_stress();

% Phase 4 - DDMA+SCF
[~,calSCF] = run_scf_validation();

% Phase 5 - Full Monte Carlo
[R5,C5] = run_mimo_comparison( ...
    calTDMA,calDDMA,calSCF,false);

[T5,D5,S90] = analyze_mimo_comparison(R5,C5);

plot_mimo_comparison(T5,R5,C5);

disp(S90)
```

## 8. Validation Scope & Limitations

- MATLAB Synthetic ADC 기반 검증
- 2 TX × 4 RX Virtual Array
- 고정 표적 반사 진폭 및 제한된 시험 장면
- SCF 블록 간 이상적인 Phase Coherence 가정
- Stage 1에서 합쳐진 표적의 Stage 2 분리 제한
- 무잡음 시험의 추가 Peak 발생 원인은 별도 검증 필요
- 실제 RF Front-end 및 안테나 위상 오차 미반영
- 실제 Radar ADC 및 하드웨어 성능 미검증

## References

- [TI MIMO Radar Application Report](https://www.ti.com/lit/an/swra554a/swra554a.pdf)
- [TI FMCW Radar Chirp Configuration](https://www.ti.com/lit/an/swra553a/swra553a.pdf)
- [TI Imaging Radar Reference Design](https://www.ti.com/lit/ug/tiduf01/tiduf01.pdf)
- [MathWorks Range-Doppler Response](https://www.mathworks.com/help/phased/ug/range-doppler-response.html)
- [MathWorks CFAR Detection](https://www.mathworks.com/help/phased/ug/constant-false-alarm-rate-cfar-detection.html)

---

[Main Repository](../../README.md) ·
[System Architecture](../../docs/mimo-architecture.md)