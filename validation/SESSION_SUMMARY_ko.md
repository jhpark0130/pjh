# 3D-GAPS 시뮬레이션 검증 작업 정리 (대화 요약)

작성일 2026-12-17. 대상 기간 2026-12-14~12-17. 작업 브랜치는 `claude/nice-ramanujan-z15r3u`이고 산출물은 모두 `validation/` 아래에 있습니다.

근거 등급 표기는 사용자 지침을 따릅니다. [Fact]는 출처나 파일로 확인한 사실, [Hypothesis]는 저자와 연도가 있는 학계의 해석, [Inference]는 출처 없는 추론, [Unverified]는 확인하지 못한 항목입니다.

## 약어 정의

| 용어 | 의미 |
|---|---|
| 3D-GAPS | 좁은 간극 안의 입자 수송과 침식·재증착을 계산하는 몬테카를로 코드 |
| CXN | charge-exchange neutral, 전하교환 중성입자 |
| D, W, Cu, Fe | 중수소, 텅스텐, 구리, 철 |
| INJ | 입자 주입면. FW17에서는 간극 입구이면서 입자가 나가는 손실면 |
| FW17, FWP17 | 각각 간극의 CAD 형상 이름, SOLPS-ITER의 제1벽 패널(first wall panel) 17 |
| `.pf` | 3D-GAPS 입력 파일 |
| Γ, Y, R_N | D 플럭스(cm⁻² s⁻¹), 스퍼터링 수율(입사 D 1개당 방출 원자 수), D의 입자 반사 계수 |
| SE | standard error, 표준오차 |
| T1, T3 | 검증 시험 1(평판 단일 플럭스), 검증 시험 3(닫힌 공동 질량 보존) |

## 1. 한눈에 보기

| 항목 | 상태 |
|---|---|
| T1 평판 단일 플럭스 벤치마크 | 방법, 입력 생성기, 판정기, 자기 시험 완료. 실제 3D-GAPS 실행은 하지 못함 |
| T3 닫힌 공동 질량 보존 검사 | 방법, 입력 생성기, 판정기, 기준 몬테카를로, 자기 시험 완료. 실제 실행은 하지 못함 |
| 발표 자료(T1) | 템플릿에 맞춘 11장 완료(슬라이드 영어, 발표자 노트 한국어) |
| "닫힌 공동 검사를 실제 실행" 요청 | 이 환경에 3D-GAPS 실행 파일이 없어 실행하지 못함. 서버에서 실행해야 함(5절) |

## 2. 대화 흐름

| 순서 | 요청 | 결과 |
|---|---|---|
| 1 | 3D-GAPS의 침식·재증착 결과가 타당한지 단순하고 확실하게 검증하는 방법 | 7가지 방법 제시(3절). 저장소가 비어 있어 실제 파일은 보지 못한 상태에서 일반 절차로 답함 |
| 2 | 방법 1(평판 단일 플럭스)의 세부 방법. 다른 대화에서 데이터를 가져올 수 있는지 | 이전 Claude Code 세션 6개를 조회. 12월 12일 FW17 세션에서 플럭스, 단위, 상수, 출력 형식 확인. 방법 문서와 판정 스크립트 작성 |
| 3 | 전부 한국어로 | `METHOD_ko.md` 작성, 스크립트 설명문 한글화 |
| 4 | `input_gapFW17_panels.m`, `input_FW17.pf`를 바탕으로 T1의 절차와 코드. MATLAB 코드를 고쳐 `.pf`를 만들고 싶음 | `input_flatplate.m` 등 도구 일체와 `PROCEDURE_ko.md`. 이전 문서의 오류를 정정(4절) |
| 5 | T1을 템플릿 PPT로(슬라이드 영어, 노트 한국어, 키워드 위주) | `T1_flat_plate_benchmark.pptx` 11장 |
| 6 | 방법 3(닫힌 공동 질량 보존)의 논리와 구현 | `03_closed_cavity/` 도구 일체와 `METHOD.md` |
| 7 | 한국어로 | `METHOD_ko.md`와 한국어 설명 |
| 8 | 닫힌 공동 검사를 실제 실행 | 실행 불가 확인(1절). 이 요약 작성으로 전환 |
| 9 | 이 채팅을 md 파일로 정리 | 이 문서 |

## 3. 처음 제시한 검증 방법 7가지

| 번호 | 방법 | 핵심 |
|---|---|---|
| 1 | 평판 단일 플럭스 해석 벤치마크 | 평판 하나, 단일 에너지, 수직 입사 D. 침식은 Γ·Y, 재증착은 0 |
| 2 | 에너지·각도 스캔 | 출력 침식률 곡선이 입력한 수율 모델 Y(E), Y(θ)를 재현하는지 |
| 3 | 닫힌 공동 질량 보존 | 출구가 없는 상자에서 스퍼터된 원자가 모두 벽에 정착하는지 |
| 4 | 두 평판 형태 계수 | 코사인 방출 기준 재증착 비율이 형태 계수와 일치하는지 |
| 5 | 극한값과 대칭 | 플럭스 0, 문턱 이하, 좌우 대칭, 1/√N 수렴 |
| 6 | 입력 확인 | 로그에 다시 출력된 매개변수와 입력 파일 대조, 발사 입자의 에너지·각도 히스토그램 |
| 7 | 독립 코드 비교 | 수백 줄의 독립 몬테카를로, 또는 다른 침식·재증착 코드와 비교 |

## 4. 정정 이력

| 시점 | 잘못된 내용 | 오류 유형 | 정정 |
|---|---|---|---|
| T1 절차 작성 | 546행의 `[w_]` 표기를 평판의 실행 D로 시험할 수 있다고 적음 | 과대 해석 | 평판에서는 스퍼터된 원자가 벽으로 돌아오지 않아 영향이 없고 시험도 불가. 마주 보는 두 평판(검증 2)에서 시험 |
| T1 판정기 | 포획 비율에 누적값 `%trap` 사용 | 열 선택 오류 | 단계별 값 `%traplaststep` 사용 |
| T3, 처음 답변 | "입사 입자 수 × Y = 총 스퍼터 원자 수"를 닫힌 상자에 적용 | 과대 해석 | 첫 충돌에서만 성립. D가 반사하면 같은 D가 여러 번 닿음. T3는 수율을 쓰지 않음 |
| T3, 처음 답변 | "매우 깊고 좁은 틈"을 닫힌 상자의 대안으로 제시 | 과대 해석 | 입구로 원자가 나가므로 탈출이 작을 뿐 0이 아님 |
| T3 설계 중 | 열린 뚜껑의 탈출 비율이 세 금속에서 같다고 가정 | 잘못된 일반화 | 기준 몬테카를로로 확인한 결과 띠 위치에 따라 다름. 띠별 형태 계수 사용 |
| T3 설계 중 | 합의 허용 오차를 면별 표준오차 제곱합으로 설정 | 통계 처리 오류 | 보존이 성립하면 면별 오차가 상쇄되어 0.5 % 누설이 통과함. 총 스퍼터량의 고정 비율 + 한 단계 지연 몫으로 변경 |

## 5. 산출물

### 5.1 T1 평판 (`validation/01_flat_plate/`)

| 파일 | 역할 |
|---|---|
| `PROCEDURE_ko.md` | 실행 절차(가장 먼저 읽을 문서) |
| `METHOD.md`, `METHOD_ko.md` | 방법. 일부 내용(실행 D, 6절 명령)은 위 정정에 따라 대체됨 |
| `input_flatplate.m` | MATLAB 함수. 템플릿 txt 없이 `.pf` 13개와 `cases.csv` 생성 |
| `check_pf.py` | 계산 전 `.pf` 기하 점검 |
| `run_flat_cases.sh` | 서버에서 케이스를 차례로 실행 |
| `flatplate_check.py` | 결과를 손계산 기준값과 비교하여 PASS/FAIL |
| `selftest.py` | 판정기 자기 시험 |
| `yields_template.csv` | 수율, 반사 계수 기준값 양식 |
| `T1_flat_plate_benchmark.pptx` | 발표 자료 11장 |

### 5.2 T3 닫힌 공동 (`validation/03_closed_cavity/`)

| 파일 | 역할 |
|---|---|
| `METHOD_ko.md`, `METHOD.md` | 논리, 설계, 절차, 기대값, 실패 해석 |
| `input_closedcavity.m` | MATLAB 함수. `.pf` 9개와 `cases.csv` 생성 |
| `check_cavity_pf.py` | 상자가 닫혀 있는지 기하 점검 |
| `cavity_check.py` | `stat.dat`와 `surf.csv`를 읽어 E1~E6 판정 |
| `cavity_mc.py` | 독립 기준 몬테카를로 |
| `selftest_cavity.py` | 판정기 자기 시험 |
| `run_cavity_cases.sh` | 서버 실행 |

## 6. 핵심 논리

### 6.1 T1: 평판 단일 플럭스

평판 위로 D가 수직 입사하고 스퍼터된 원자는 모두 INJ로 빠져나가므로 재증착은 기하학적으로 0입니다. 코드는 손계산 값 다섯 가지를 재현해야 합니다.

| 점검 | 기대값 |
|---|---|
| C1 단계당 주입 D | Γ · A · Δt (A는 INJ 면적, Δt는 단계 시간) |
| C2 D 포획 비율 | 1 − R_N |
| C3 단계당 스퍼터 원자 수 | Y · Γ · A · Δt |
| C4 재증착 | 0 |
| C5 침식 깊이 속도 | Y · Γ / n (n은 원자 수밀도) |

판정 기준은 |계산 − 기대| ≤ max(3 SE, 2 %)입니다. 수율 자료 없이 판정되는 항목(주입 D, 반사 상수가 정한 포획 비율, 재증착 0, 100 eV에서 W 스퍼터링 0, 플럭스 선형성, 시드 산포)과 수율 자료가 필요한 항목이 나뉩니다. 케이스는 13개이며, P0과 P90이 `AM_CTE` 각도 값이 법선 기준인지 표면 기준인지 알아내는 탐사 케이스입니다.

### 6.2 T3: 닫힌 공동 질량 보존

출구가 없는 상자에서는 스퍼터된 원자가 모두 어떤 벽에 정착해야 하므로, 3D-GAPS가 독립적으로 쓰는 두 장부(표면별 순 변화율, `stat.dat`의 스퍼터량과 포획 비율)가 같은 결론을 내야 합니다.

| ID | 항등식(닫힌 상자) |
|---|---|
| E1 | 금속마다 모든 면의 순 변화율 합 = 0 |
| E2 | D의 순 변화율 합 = 주입률, D 포획 100 % |
| E3 | 금속별 `ephys`의 `%traplaststep` = 100 % |
| E4 | 수직 입사, 반사 없음이면 옆벽과 뚜껑에 D가 닿지 않고 바닥 띠가 폭에 비례해 받음 |

통과한 점검이 의미를 가지려면 같은 점검이 실패할 수 있어야 하므로 열린 뚜껑을 음성 대조로 둡니다. 열린 뚜껑에서 원소별 탈출 비율은 그 띠에서 뚜껑으로 가는 형태 계수와 같아야 합니다(E6). 100 mm 정육면체에서 바닥 전체는 0.1998, 띠별로는 W와 Fe가 0.1916, 가운데 Cu가 0.2163입니다. 높이 50, 200 mm에서는 각각 0.4153, 0.0686입니다. 이 값은 수율과 무관합니다. 표면 합계로 구한 탈출 비율과 `stat.dat`로 구한 탈출 비율의 일치(E5)는 "INJ가 유일한 출구"라는 `erosion_rate.py`의 가정을 독립적으로 점검합니다.

T1(평판 0 %), 열린 상자(1 − 띠 형태 계수), 닫힌 상자(100 %)는 `ephys`의 `%traplaststep`에 대한 서로 독립인 기대값 세 개를 줍니다. 이 열의 의미는 확인하지 못했으므로 [Unverified], 세 시험으로 해석을 확정하는 것이 목표입니다.

뚜껑 종류(`ST_Reflection`, `ST_Normal`, `ST_Sticking`, 투과 INJ 아래의 벽 뚜껑)의 동작을 알 수 없어서 네 후보를 탐사 케이스로 먼저 실행하고, E1과 E3을 통과한 종류를 `S.lid_closed`에 넣어 일반 케이스에 씁니다.

## 7. 이 세션에서 한 시험과 하지 못한 것

| 시험 | 결과 |
|---|---|
| Octave 8.4에서 두 생성기 실행 | T1 `.pf` 13개, T3 `.pf` 9개와 각 `cases.csv` 생성 |
| 생성한 `.pf`와 `input_FW17.pf`의 구역별 비교 | 의도한 줄만 다름 |
| `check_pf.py`, `check_cavity_pf.py` | 원본과 생성 파일 모두 실패 0건. 옆벽을 짧게 만든 사본은 2건 실패 |
| T1 `selftest.py` | 정상 결과 PASS, 결함 7종 모두 FAIL |
| T3 `selftest_cavity.py` | 정상 결과 104 PASS, 0 FAIL. 누설, 장부 오류, D 손실, 비스듬한 D, 잘못된 백분율, 닫히지 않는 뚜껑, 잘못된 높이, 뚜껑 행 누락을 의도한 점검에서 잡음 |
| 형태 계수 공식 | 코사인 법칙 직접 표본 200만 개와 0.1996 대 0.1998, 기준 몬테카를로와 통계 오차 안에서 일치 |
| 실행 스크립트 | 가짜 실행 파일로 폴더 구조와 `erosion_rate.py` 인자 확인 |
| PPT | LibreOffice 렌더링으로 11장 확인, 개체 ID 중복 없음, 한국어 노트 11장 |

하지 못한 것은 다음과 같습니다.

- 실제 3D-GAPS 실행. 이 환경에는 실행 파일 `gap.prg.gcc`가 없고(스크래치패드의 가짜 실행 파일만 있음), 연결된 사용자 컴퓨터 폴더와 저장소 목록도 비어 있었습니다. 3D-GAPS는 ITER 서버(`~/codes/runs_gapFW17/...`)에서 실행되어 왔습니다.
- 실제 MATLAB에서의 생성기 실행(Octave로만 시험).
- 새 면 이름(`BottomW`, `SideXm`, `INJ`, `Lid`)에 대한 `erosion_rate.py`의 동작.
- 계산식의 원문 확인. Eckstein & Preuss(2003) 논문과 Springer 표는 네트워크 차단으로 열지 못했습니다. T1 판정기의 맞춤식과 계수(q 0.0183, λ 0.1572, μ 1.4521, Eth 228.84 eV)는 기억에 의존한 값입니다 [Unverified].

## 8. 확인하지 못한 가정

| 가정 | 확인 방법 |
|---|---|
| `AM_CTE` 각도 값이 법선 기준인지 표면 기준인지 | T1의 P0, P90 실행. 수직 입사에서 수율이 크고 반사가 작은 쪽을 선택 |
| x 방향 주기 경계 `PeriodicSideL/R`(y 쌍의 규칙을 본떠 만듦)의 동작 | T1 실행. 수직 입사에서는 C1~C4에 영향이 없다고 추정 |
| ephys 줄 `%traplaststep`이 재증착 비율인지 | T1(0 %), T3 열린 상자, T3 닫힌 상자 결과의 조합 |
| `ST_Reflection`, `ST_Sticking`, `ST_Transparent`의 동작과 각 종류에서 D 원천의 동작 | T3 닫힘 탐사 |
| `erosion_rate.py`가 새 면 이름과 벽 뚜껑 행을 처리하는지 | T3 실행 후 `surf.csv` 확인. 없으면 E3으로 확인 |
| `RM_FIT`에서 상수 `A[0][0]`이 상수 반사 계수를 주는지 | T1 `A1000_R25` 케이스 |
| `cxn_tab.dat`의 열 배치 | 파일을 보고 `read_cxn_tab`을 맞춤 |
| 코드가 입자를 단계 안에서 끝까지 추적하는지 | T3 E1의 잔여량이 단계 수를 늘려도 줄지 않으면 지연이 큼 |
| FW17 로그에서 `ephys`가 0단계에 0, 1단계부터 값이 있음 | 한 단계 지연의 가능성으로 보고 평균은 5단계 이후만 사용 |

## 9. 서버에서 실행하는 절차

### 9.1 T3 닫힌 공동 (요청받은 실행)

1. MATLAB에서 입력 생성: `input_closedcavity('cases')`
2. 기하 점검: `python3 -I check_cavity_pf.py cases/input_cav_*.pf` (실패 0건)
3. 닫힘 탐사와 열린 뚜껑 대조를 먼저 실행
   ```bash
   SRC=~/codes/runs_gapFW17/FWP17 RUNS=~/codes/runs_cavity ./run_cavity_cases.sh K_refl K_norm K_stick K_transp K_open
   python3 -I cavity_check.py batch --cases cases/cases.csv --runs ~/codes/runs_cavity --only K_refl,K_norm,K_stick,K_transp,K_open
   ```
4. 출력의 "closure probe" 줄에서 상자를 닫은 종류를 `S.lid_closed`에 넣고 다시 생성
5. 나머지를 실행하고 전체 판정
   ```bash
   RUNS=~/codes/runs_cavity JOBS=4 ./run_cavity_cases.sh
   python3 -I cavity_check.py batch --cases cases/cases.csv --runs ~/codes/runs_cavity --out result.csv
   ```

T3의 수직 입사 케이스는 T1에서 정한 각도 값(`S.ang_normal`)을 써야 하므로, 가능하면 T1의 P0, P90을 먼저 실행하는 편이 좋습니다.

### 9.2 결과를 가져오면 할 수 있는 일

- `cavity_check.py batch`의 전체 출력, 각 케이스의 `run.log` 끝부분, `surf.csv` 한두 개를 붙여 주시면 실패 양상을 해석할 수 있습니다.
- 닫는 뚜껑이 없거나 `erosion_rate.py`가 새 면 이름을 처리하지 못하면, 입력 생성기의 면 이름이나 뚜껑 구성을 고칩니다.
- 실제 `ERO.DATA` 수율과 반사 계수를 받으면 T1의 수율 기준값 층도 판정할 수 있습니다.

## 10. 현재까지의 결론

- 이 세션에서 확인된 것은 도구의 논리와 일관성입니다. 생성기와 판정기가 올바르게 동작한다는 점과, 정상 결과와 결함 결과를 구분한다는 점이 가상 데이터로 확인되었습니다.
- 3D-GAPS의 출력이 타당한지에 대한 결론은 아직 없습니다. 이 결론은 서버 실행 결과를 판정기에 넣어야 얻을 수 있습니다.

## 참고 자료

- [University of Waterloo ME 353 형태 계수 학습 자료](https://www.mhtlab.uwaterloo.ca/courses_old/me353/maple/rad/view11.html): 정렬된 평행 직사각형 형태 계수 식의 배경(Howell, A Catalog of Radiation Configuration Factors, 1982).
- [형태 계수 모음](https://www.scribd.com/doc/201836127/Radiation-View-Factors): X = Y = 1에서 0.1998이라는 표값(Howell 인용). 카탈로그 원문은 읽지 못했습니다.
- [Eckstein & Preuss 2003, New fit formulae for the sputtering yield](https://www-eng.lbl.gov/~dleitner/USPAS_2016_Fundamental_Of_Ion_Sources/Reference%20Material/Sputtering/Eckstein_Sputtering_JNM2003.pdf): 접속이 차단되어 읽지 못했습니다.
- [Bohdansky 1984, NIM B 2, 587](https://ui.adsabs.harvard.edu/abs/1984NIMPB...2..587B/abstract): 서지 사항만 확인했습니다.
- 사용자가 제공한 `input_FW17.pf`, `input_gapFW17_panels.m`, `TEMPLATE2.pptx`와 2026년 12월 12일 FW17 세션의 `stat.dat` 형식 및 출력값(Γ = 8.7607×10¹⁵ cm⁻² s⁻¹, INJ 면적 65 cm²).
