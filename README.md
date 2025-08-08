# Fine-Gray Time-Splitting Analysis Study

이 프로젝트는 Cox 회귀분석과 Fine-Gray 경쟁위험 분석에서 시간 분할(time-splitting)이 통계적 추정에 미치는 영향을 체계적으로 분석한 연구입니다.

## 디렉토리 구조

```
timesplit_study/
├── README.md                           # 이 파일
├── comprehensive_cut_simulation.R      # 메인 시뮬레이션 코드
├── simulation_results_20250808_180330/ # 최종 시뮬레이션 결과
├── report/                             # 종합 보고서 및 결과
│   ├── comprehensive_analysis_report.md # 종합 분석 보고서
│   ├── comprehensive_cut_simulation.R   # 시뮬레이션 코드 사본
│   ├── simulation_report.md            # 자동생성 결과 보고서
│   ├── performance_summary.csv         # 성능 지표 데이터
│   ├── all_simulation_results.csv      # 전체 시뮬레이션 결과
│   └── *.png                          # 결과 시각화 그래프
└── old_files/                         # 개발 과정의 구버전 파일들
    ├── cox_comparison.R               # 초기 Cox 비교 코드
    ├── finegray_comparison.R          # Fine-Gray 비교 코드
    └── ... (기타 개발 중간 파일들)
```

## 주요 결과

### 핵심 발견
1. **Cox 회귀분석**: 시간 분할이 결과에 영향 없음
2. **Fine-Gray 분석**: Cut = 5 구간에서 최적 성능 (RMSE: 0.075268)
3. **수학적 원리**: Fisher 정보행렬과 클러스터링 효과의 균형점

### 최적 성능 지표 (Cut = 5)
- **RMSE**: 0.075268 (최저)
- **커버리지**: 94.6% (95% 목표에 근접)
- **SE 비율**: 1.002 (가장 정확한 표준오차 추정)

## 실행 방법

### 1. 테스트 모드 (빠른 확인)
```r
# comprehensive_cut_simulation.R에서
MODE <- "test"  # 5,000 모집단, 10회 시뮬레이션
source("comprehensive_cut_simulation.R")
```

### 2. 프로덕션 모드 (최종 결과)
```r
# comprehensive_cut_simulation.R에서  
MODE <- "production"  # 100,000 모집단, 500회 시뮬레이션
source("comprehensive_cut_simulation.R")
```

## 보고서 위치

- **종합 분석 보고서**: `report/comprehensive_analysis_report.md`
  - 수학적 원리, 결과 해석, 실용적 권고사항 포함
- **시뮬레이션 결과**: `report/simulation_report.md`
  - 자동생성된 성능 지표 및 시각화

## 주요 기술 요소

- **생존분석**: Cox 회귀, Fine-Gray 경쟁위험
- **시간 분할**: survSplit() 함수 활용
- **시뮬레이션**: 편향, RMSE, 커버리지 분석
- **수학적 모델링**: Fisher 정보행렬, 부분우도

## 권고사항

1. **일반적 사용**: Fine-Gray default 설정 권장
2. **정밀 분석**: Cut = 5 구간 사용 고려
3. **장기 추적**: Cut = 2-5 범위에서 선택

---
**생성일**: 2025-08-08  
**분석 도구**: R, survival package, ggplot2