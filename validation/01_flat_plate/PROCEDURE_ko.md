# 검증 1 실행 절차: 평판 단일 플럭스 해석 벤치마크

작성일 2026-12-16. 대상 파일은 사용자가 올린 `input_gapFW17_panels.m`과 `input_FW17.pf`입니다. 근거 등급은 [Fact] 파일이나 출력에서 확인, [Inference] 이 문서의 추론, [Unverified] 확인하지 못한 항목입니다.

## 0. 이전 문서(METHOD.md, METHOD_ko.md)의 정정

| 항목 | 잘못된 내용 | 오류 유형 | 정정 |
|---|---|---|---|
| 실행 D | 546행의 `[w_]` 표기가 W 반사에 영향을 주는지 평판으로 시험한다고 적음 | 과대 해석(overscoped) | 평판에서는 스퍼터된 원자가 벽으로 돌아오지 않으므로 이 표기는 결과에 영향이 없고 시험할 수도 없습니다. 마주 보는 두 평판(검증 2)에서 시험합니다. 이 절차는 실행 D를 포함하지 않습니다. |
| 검사 스크립트 | 포획 비율에 누적값 `%trap`을 사용 | 열 선택 오류 | 단계별 값 `%traplaststep`을 평균합니다. |
| 명령 | `flatplate_check.py expected/check` | 개정 | `expected/batch`로 바뀌었으므로 METHOD 문서 6절의 명령 대신 이 문서 4절을 따릅니다. |

## 1. 파일

| 파일 | 역할 |
|---|---|
| `input_flatplate.m` | MATLAB 함수 파일. 템플릿 txt 없이 `.pf` 전체와 `cases.csv`를 씁니다 |
| `check_pf.py` | 계산 전에 `.pf`의 기하와 입력값을 점검합니다 |
| `run_flat_cases.sh` | 서버에서 케이스를 차례로 실행하고 `erosion_rate.py` 표를 만듭니다 |
| `flatplate_check.py` | 결과를 기준값과 비교하여 PASS 또는 FAIL을 판정합니다 |
| `selftest.py` | 판정기 자체를 가상 결과로 시험합니다 |
| `yields_template.csv` | 수율과 반사 계수 기준값을 채우는 양식입니다 |

## 2. 모델

`input_FW17.pf`의 SECTION 00~03, 05~07을 그대로 복사하고 아래 항목만 바꿨습니다. 두 파일의 구역별 비교에서 달라진 줄은 이 표의 항목과 TaskName, 시드, 단계 수뿐입니다 [Fact, 이 세션에서 비교].

| 항목 | FW17 | 평판 |
|---|---|---|
| 벽 면 | 24개 면(WallR1~L10, Bottom) | 같은 평면 위의 띠 3개 `PlateW`, `PlateCu`, `PlateFe`(폭 같음, 법선 +z, z=0) |
| INJ | 65 mm × 100 mm, z=55.26 mm | 100 mm × 100 mm, z=20 mm, `ST_LossRegion`. 면적 100 cm² |
| 주기 경계 | y 방향 한 쌍 | y 쌍은 그대로, x 쌍 `PeriodicSideL/R`을 y 쌍과 같은 규칙으로 추가 [Unverified] |
| `mDbgn` 에너지, 각도, 반사 | EM_CXN 또는 EM_TAB, AM_ISO, RM_ERO | 케이스마다 지정(EM_CTE 또는 EM_TAB, AM_CTE, RM_FIT 또는 RM_ERO) |
| `[_d] A[0][0]` | 0.5 | 케이스마다 지정(RM_FIT에서 상수 반사 계수) |
| 546행 | `[w_]` | `[_w]`로 바로잡음. 시험하려면 스크립트의 `S.w_typo`를 true로 |

띠 3개는 서로 같은 평면에 있어 서로를 보지 못하고, 수직 입사한 D는 띠마다 폭에 비례한 몫을 받습니다. 한 번의 실행으로 W, Cu, Fe를 모두 시험할 수 있는 이유입니다 [Inference].

## 3. 케이스

| 케이스 | 설정 | 시험하는 내용 |
|---|---|---|
| P0, P90 | RM_ERO, 1000 eV, AM_CTE 값 0과 90 | `AM_CTE`의 각도 값이 법선에서 잰 각도인지 면에서 잰 각도인지 |
| A100, A300, A1000, A3000 | 반사 없음, 100~3000 eV | 주입량, 수율의 에너지 의존성, 100 eV에서 W 스퍼터링 0 |
| A1000_R25 | RM_FIT, 상수 반사 0.25 | 반사 계수 → 포획 비율 1−R_N=0.75 |
| A1000_x2 | 플럭스 2배 | 선형성 |
| A1000_s1, A1000_s2 | 시드 1, 2 | 통계 산포가 허용 오차보다 작은지 |
| B100, B1000 | RM_ERO | ERO 반사 자료의 R_N을 문헌값과 비교 |
| E_TAB | EM_TAB, FWP17의 `cxn_tab.dat` | 실제 스펙트럼의 유효 수율 Σ pᵢ⟨Y⟩ᵢ |

## 4. 절차

**단계 1. 입력 파일 생성(MATLAB).** 저장소의 폴더에서 다음을 실행합니다. 함수 파일이므로 템플릿 txt는 필요 없습니다.

```matlab
input_flatplate('cases')
```

`cases/`에 `input_flat_*.pf` 13개와 `cases.csv`가 생깁니다. 콘솔에 단계당 주입 D가 8.7607×10¹⁷ atoms로 출력되어야 합니다(Γ × 100 cm² × 1 s).

**단계 2. 입력 점검(계산 전).**

```bash
python3 -I check_pf.py cases/input_flat_A1000.pf ~/codes/input_FW17.pf
```

두 번째 파일은 같은 규칙을 원본에 적용하는 대조용입니다. 실패 0건이어야 합니다. 이 세션에서는 두 파일 모두 0건이었습니다 [Fact].

**단계 3. 판정기 자체 시험.**

```bash
python3 -I selftest.py --cases cases/cases.csv
```

올바른 가상 결과는 모두 PASS, 결함 6종과 각도 규약 반대 1종은 해당 항목에서 FAIL이어야 합니다. 이 세션에서는 통과했습니다 [Fact].

**단계 4. 각도 규약 확인(P0, P90만 먼저).**

```bash
cd cases
SRC=~/codes/runs_gapFW17/FWP17 RUNS=~/codes/runs_flat ~/path/to/run_flat_cases.sh P0 P90
python3 -I flatplate_check.py batch --cases cases.csv --runs ~/codes/runs_flat --only P0,P90
```

출력의 "angle convention probe" 줄이 수직 입사에 해당하는 `Ainj_value`를 알려 줍니다. 값이 90이면 `input_flatplate.m`의 `S.ang_normal`을 90으로 고치고 단계 1을 다시 실행합니다 [Inference: 수직 입사에서 수율이 크고 반사가 작은 쪽을 고름].

**단계 5. 나머지 실행.**

```bash
SRC=~/codes/runs_gapFW17/FWP17 RUNS=~/codes/runs_flat JOBS=4 ~/path/to/run_flat_cases.sh
```

각 케이스는 20단계입니다. 소요 시간은 측정하지 못했습니다 [Unverified]. 비정상 종료한 케이스는 로그 끝부분이 출력됩니다.

**단계 6. 수율 기준값 준비.** 판정은 두 층으로 나뉩니다.

| 층 | 필요한 자료 | 판정 항목 |
|---|---|---|
| 표 비의존 | 없음 | C1 주입 D, C2의 RM_FIT 포획 비율, C4 재증착 0, A100의 W 스퍼터링 0, 플럭스 선형성, 시드 산포, 에너지 증가 순서 |
| 표 의존 | `yields.csv` | C3 스퍼터량, C5 깊이 속도, B 케이스의 C2, E_TAB 유효 수율 |

`yields_template.csv`를 `yields.csv`로 복사하여 `Y`(수율)와 `RN`(반사 계수)을 채웁니다. 값의 출처는 우선순위대로 코드의 `ERO.DATA`, Eckstein 1998(IPP 9/117) 표, SDTrimSP 결과입니다. 확인된 값은 D→W 500 eV의 Y=2.2×10⁻³과 R_N=0.65(100 eV), 0.52(1000 eV)뿐이며 [Fact, 학습 계획 문서의 인용], 100, 300, 1000, 3000 eV의 값은 직접 채워야 합니다. 표 대신 `--fit w=0.0183,0.1572,1.4521,228.84` 같은 맞춤식 계수도 쓸 수 있으나 식과 계수 모두 기억에 의존한 값입니다 [Unverified].

**단계 7. 판정.**

```bash
python3 -I flatplate_check.py batch --cases cases/cases.csv --runs ~/codes/runs_flat \
    --yields yields.csv --cxn-tab ~/codes/runs_gapFW17/FWP17/cxn_tab.dat --out result.csv
```

종료 코드가 0이면 FAIL이 없습니다. 기준은 |계산−기대| ≤ max(3 SE, 2 %)이고, 기대값이 0인 항목은 항목별 절대 바닥값(스퍼터량은 주입량의 10⁻⁵ 배, 재증착 비율은 0.1 %)을 씁니다.

## 5. 결과 해석

| 양상 | 가능한 원인 |
|---|---|
| C1이 10²배 또는 10⁴배 어긋남 | 플럭스나 면적의 cm와 m 혼동, INJ 면적 해석 |
| C1 통과, C3이 모든 에너지에서 같은 배율로 어긋남 | 수율을 입사 D가 아니라 포획 D로 규격화했거나 수율 자료가 다름 |
| A100에서 W 스퍼터링이 0이 아님 | 수율 조회에 문턱 에너지가 반영되지 않음 |
| C2가 1−R_N과 다름(A1000_R25) | `A[0][0]`이 상수 반사 계수로 쓰이지 않음. RM_FIT의 다른 계수가 기본값 0이라는 전제를 확인 [Unverified] |
| C4에서 재증착이 0보다 큼 | INJ가 유일한 출구가 아니거나 x 방향 주기 경계의 해석이 다름 |
| A 케이스 전체가 같은 배율로 어긋나고 P 케이스의 권고가 90 | 각도 규약. `S.ang_normal`을 바꾸고 다시 생성 |
| A는 통과, E_TAB만 실패 | EM_TAB 에너지 추출 또는 `cxn_tab.dat` 구간 해석 |
| 선형성 실패 | 플럭스에 비례하지 않는 가중치 처리 |

## 6. 확인하지 못한 사항

- x 방향 주기 경계 `PeriodicSideL/R`은 y 쌍의 규칙(e2 = e0 × e1, `tp.I = -1 1 -1`)을 따라 만든 것이고 3D-GAPS에서 실행해 보지 않았습니다 [Unverified]. 수직 입사에서는 D가 옆면에 닿지 않고, 스퍼터된 원자는 옆면을 지나도 평판에 돌아오지 못하므로 C1~C4에는 영향이 없다고 추정합니다 [Inference].
- `AM_CTE`의 각도 값 정의, ephys 줄의 `%traplaststep`이 "재증착된 비율"을 뜻하는지, `cxn_tab.dat`의 열 배치는 확인하지 못했습니다 [Unverified]. 각각 단계 4의 탐사, C4의 해석, `read_cxn_tab`에서 가정을 명시해 두었습니다.
- FW17 로그에서 ephys는 0단계에 0이었고 1단계부터 값이 생겼습니다 [Fact]. 그래서 평균은 5단계 이후만 사용합니다.
- 이 검증은 ISO와 COS 입사 분포를 시험하지 않습니다. 각도 분포의 정의는 별도 검증이 필요합니다.

## 7. 이 세션에서 한 시험

| 시험 | 결과 |
|---|---|
| Octave 8.4에서 `input_flatplate('cases')` 실행 | 13개 `.pf`와 `cases.csv` 생성 |
| 생성한 `.pf`와 `input_FW17.pf`의 구역별 비교 | 의도한 줄만 다름 |
| `check_pf.py`를 원본과 생성 파일에 적용 | 실패 0건 |
| `selftest.py` | 정상 결과 PASS, 결함 7종 모두 FAIL |
| `run_flat_cases.sh`를 가짜 실행 파일로 실행 | 폴더 구조와 `erosion_rate.py` 인자 정상 |

MATLAB 자체, 실제 3D-GAPS 실행, 실제 `erosion_rate.py`와의 연동은 시험하지 못했습니다.
