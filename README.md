# FMCW Radar DSP with Detection-Centric Sparse Processing

## 1. 프로젝트 개요

FMCW Radar DSP 파이프라인 구현 및 검출 중심의 희소 처리(Sparse Processing) 최적화.

**핵심 목표:** 표적 검출 성능을 고려한 선택적 Doppler FFT·CFAR 연산량 절감 및 메모리·데이터 접근 비용 분석.
**현재 프로젝트** · [2 TX × 4 RX FMCW MIMO 레이더 아키텍처 — TDMA, DDMA, TDMA+SCF 포인트 클라우드 비교](docs/mimo-architecture.md)

## 현재 프로젝트

### [FMCW MIMO Radar Signal Processing](src/mimo/README.md)

2 TX × 4 RX 기반 TDMA, DDMA, DDMA+SCF 포인트 클라우드 비교.

- Synthetic ADC → Range-Doppler → CFAR → AoA → 3D Point Cloud
- 51개 실험 조건, 10,752회 Pipeline 실행
- 검출 성능, 표적 분리 성능 및 송신 에너지 Trade-off 분석

[Project README](src/mimo/README.md) ·
[System Architecture](docs/mimo-architecture.md) ·
[Experimental Results](output/mimo/phase5/final/)

---


### 주요 결과 요약

**조건:** MATLAB 기반 2표적 시뮬레이션(정적 클러터 미포함), SNR 20 dB, 약한 표적 진폭 0.005, ROI 임계값 3 dB.
- **연산량:** Balanced 설정(Top-K 6, FFT 상한 200)에서 Doppler FFT 2,000 → 176회(**91.2% 절감**), Range+Doppler FFT 연산량 모델 기준 **21.1% 절감**.
- **데이터 접근:** 동일한 Integral-Image CFAR 비용 모델 기준 논리적 데이터 접근량 **29.46% 절감**.
- **검출 성능:** 별도 30회 독립 잡음 시험에서 Dense/Sparse 모두 **60/60 표적 매칭**(Range/Doppler ±1 Bin 기준). ROI 임계값 6 dB에서는 Sparse **30/60**으로 감소.
- **검증:** FFT·CFAR 정확성, 표적 검출 및 연산 비용 비교. 전체 회귀 검증 **16/16 PASS**.

**검증 범위:** MATLAB Synthetic Data 기반. 실제 Radar 데이터 및 하드웨어 지연시간·메모리 사용량·전력 소비는 미측정.


## 2. 처리 구조

```text
ADC Cube (Fast Time × RX × Slow Time)
                ↓
         Dense Range FFT
                ↓
        ROI Candidate Selection
                ↓
        Top-K / FFT Budget
                ↓
       CFAR Training / Guard Margin
                ↓
       Selective Doppler FFT
                ↓
           ROI-Only CFAR
                ↓
           Peak Grouping
                ↓
         2D Angle FFT / AoA
                ↓
          3D Point Cloud
                ↓
              CSV
```

### Radar Configuration

| Parameter | Value |
|---|---:|
| Carrier Frequency | 77 GHz |
| Bandwidth | 1 GHz |
| Chirp Duration | 50 μs |
| Sampling Frequency | 20 MHz |
| Samples per Chirp | 1,000 |
| Chirps per Frame | 64 |
| RX Array | 4 RX (2×2 Planar) |
| Range Resolution | 0.15 m |
| Nominal Pfa | 10⁻⁵ |

## 3. 최적화 구조

### ROI Candidate Selection

```text
Range Energy
      ↓
Median Noise Floor
      ↓
Adaptive Threshold
      ↓
Candidate Range Bins
```

Doppler FFT 이전에 후보 Range Bin을 선택하여 불필요한 후속 연산 감소.

### Selective Doppler FFT & ROI CFAR

```text
Candidate Range Bins
        ↓
Training / Guard Margin
        ↓
Selective Doppler FFT
        ↓
ROI-Only CFAR
```

선택된 ROI와 CFAR 계산에 필요한 주변 영역만 처리.

### Bounded Workload

- Top-K Bin / Block Selection
- Doppler FFT 연산량 상한 설정
- 표적 밀도 증가 및 최악 조건에서의 처리 비용 검증

## 4. 주요 검증 결과

### 연산량 비교

Balanced Sparse 설정: 약한 표적 진폭 0.005, ROI Threshold 3 dB.

| 항목 | Dense | Sparse | 절감률 |
|---|---:|---:|---:|
| Doppler FFT Count | 2,000 | 176 | 91.20% |
| CFAR CUT Count | 25,920 | 216 | 99.17% |
| Combined FFT Work | 100% | 78.90% | 21.10% |

- Combined FFT Work: Range FFT와 Doppler FFT의 N log₂N 연산량 모델
- 동일 Integral-Image CFAR 모델 기준 논리적 데이터 접근량 절감: 29.46%

### Dense / Sparse Doppler 비교

![Dense vs Sparse Doppler](output/phase2/02_selective_doppler_regression/dense_vs_selective_doppler_rd_map.png)

### 검출 성능 비교

실제 Sparse FFT 및 ROI CFAR를 적용한 검증 결과.

| 조건 | Dense Hits | Sparse Hits |
|---|---:|---:|
| SNR 20 dB / ROI 3 dB | 60/60 | 60/60 |
| SNR 20 dB / ROI 6 dB | 60/60 | 30/60 |
| SNR 10 dB / ROI 3 dB | 30/60 | 30/60 |

- 공통 검출 표적의 거리·속도·각도 추정값 차이: 0
- 높은 ROI Threshold에서 약한 표적의 검출 손실 발생
- **CFAR 계수 구분:** 위 Dense/Sparse 검출 성능 비교는 기존 계수(α ≈ 11.825) 사용
- **별도 Pfa 검증:** 4-RX 보정 계수(α = 4.8) 적용 시 독립 검증 Pfa = 1.003086 × 10⁻⁵.

### ROI Threshold Trade-off

![ROI Threshold Trade-off](output/phase2/04_roi_threshold_sweep_miss_rate/roi_threshold_miss_rate_vs_doppler_workload.png)

### Top-K 연산량 제한

![Top-K Workload](output/phase2/09_topk_bounded_workload/topk_budget_and_weak_target_tradeoff.png)

<details>
<summary>추가 검증 그래프</summary>

### ROI Candidate Selection

![ROI Selection](output/phase2/01_baseline_roi_gating/pre_doppler_roi_energy_threshold_6dB.png)

### ROI CFAR Training Margin

![CFAR Margin](output/phase2/03_roi_cfar_training_margin/roi_cfar_margin_and_detections.png)

### Noise-Only Pfa

![Noise-Only Pfa](output/phase2/05_noise_only_monte_carlo_pfa/noise_only_pfa_vs_roi_threshold.png)

### CFAR Calibration

![CFAR Calibration](output/phase2/06_cfar_pfa_calibration/cfar_pfa_calibration_and_holdout_validation.png)

### Weak Target Detection

![Weak Target](output/phase2/07_calibrated_cfar_detection_validation/calibrated_cfar_weak_target_tradeoff.png)

### ROI Block Processing

![ROI Blocks](output/phase2/08_roi_merge_block_processing/merged_roi_blocks_and_cfar_regression.png)

### Top-K Bin / Block 비교

![Bin vs Block](output/phase2/10_topk_blocks_comparison/topk_bins_vs_blocks_tradeoff.png)

</details>

**모듈화 및 기존 Script 제거 후 전체 Regression: 16/16 PASS**

상세 검증 결과: [`output/phase2/`](output/phase2/)


## 5. Repository Structure

```text
matlab_fmcw_pointcloud/
│
├── main.m                          # 기본 Radar DSP 파이프라인 실행
├── run_radar_pipeline.m            # 전체 DSP 처리 모듈 연결 및 실행
├── phase2_main.m                   # Dense Baseline 및 ROI 최적화 기준 설정
├── run_phase2.m                    # 개별 Phase 2 실험 실행
├── run_phase2_regression_suite.m   # 전체 16개 실험 회귀 검증
│
├── src/                            # 핵심 DSP 처리 모듈
│   ├── config/                     # Radar 파라미터 및 시스템 설정
│   ├── simulation/                 # 다중 표적 및 잡음 기반 ADC Cube 생성
│   ├── processing/                 # Range FFT, Doppler FFT, Static Clutter 처리
│   ├── detection/                  # 2D CA-CFAR 검출 및 Peak Grouping
│   ├── angle/                      # 2D Angle FFT 기반 방위각 및 고각 추정
│   ├── optimization/               # ROI 선택, Sparse Processing, 연산량 제한
│   └── output/                     # 3D Point Cloud 생성, 시각화 및 결과 저장
│
├── experiments/
│   └── phase2/                     # 최적화 및 성능 분석 실험 15개
│
├── tests/                          # 알고리즘 정확성 및 Dense/Sparse 동등성 검증
│
├── output/                         # CSV 및 정량적 검증 결과
│   └── phase2/                     # 최적화 단계별 그래프 및 분석 결과
│
├── plots/                          # 기본 DSP 파이프라인 시각화 결과
└── README.md                       # 프로젝트 구조 및 주요 결과
```

핵심 DSP 처리 모듈과 실험·검증 코드 분리.
각 처리 단계의 독립적인 수정, 검증 및 확장이 가능한 구조로 구성.


## 6. 기술적 고려사항

- 개별 처리 단계의 최적화와 전체 파이프라인의 연산량 절감 구분
- 약한 표적의 검출 손실과 연산량 간 균형
- 표적 밀도 증가에 따른 최대 연산량 제한

**검증 범위:** MATLAB 시뮬레이션 기반 검출 성능, 연산량 및 논리적 메모리 접근 비용 분석.

실제 Radar ADC 데이터, 하드웨어 지연시간, 최대 메모리 사용량, 물리적 데이터 전송량 및 전력 소비는 미측정.

## References

- [TI mmWave SDK](https://www.ti.com/tool/MMWAVE-SDK)
- [TI AWR1843](https://www.ti.com/product/AWR1843)
- [MathWorks Range-Doppler Response](https://www.mathworks.com/help/phased/ug/range-doppler-response.html)
- [MathWorks 2D CFAR Detector](https://www.mathworks.com/help/phased/ref/phased.cfardetector2d-system-object.html)
