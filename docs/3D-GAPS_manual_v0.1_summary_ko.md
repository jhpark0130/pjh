# 3D-GAPS 단축 매뉴얼 v0.1 정리

작성일 2026-12-19.

## 0. 이 문서의 출처와 한계

이 환경에는 3D-GAPS 매뉴얼 원본 파일이 없습니다. 컨테이너와 Claude 문서·아티팩트를 검색했으나 매뉴얼 PDF나 텍스트는 발견되지 않았습니다. 매뉴얼은 사용자가 다른 대화에서 제공했고, 그 대화에서 만든 문서 "3D-GAPS 5일 실전 학습 계획"에 매뉴얼에서 확인한 내용이 [Fact: 3D-GAPS 단축 매뉴얼 v0.1, 사용자 제공]으로 기록되어 있습니다. 이 문서의 2~5절은 그 기록을 옮겨 정리한 것이며 매뉴얼의 원문 복사본이 아닙니다. 쪽 번호와 원문 표현은 알 수 없습니다.

근거 등급은 다음과 같이 표기합니다.

| 표기 | 의미 |
|---|---|
| [매뉴얼] | 학습 계획 문서가 매뉴얼에서 확인했다고 기록한 내용 |
| [pf] | 사용자가 제공한 `input_FW17.pf`의 줄이나 주석에서 직접 확인한 내용 |
| [세션] | 2026년 12월 12일 FW17 세션에서 소스 코드나 실행 로그로 확인했다고 기록된 내용 |
| [Inference] | 이 문서의 추론 |
| [Unverified] | 확인하지 못한 항목 |

원본을 올려 주시면 쪽 번호가 있는 원문 기준 정리본으로 바꿀 수 있습니다. 매뉴얼이 참조하는 `3D-GAPS__notes_for_ERO-users.pdf`와 `3D-GAPS__particle_models.pdf`도 같은 학습 계획 문서에서 "확보하지 못함"으로 기록되어 있습니다. 모델별 정의는 후자에 있다고 합니다 [매뉴얼].

## 약어 정의

| 용어 | 의미 |
|---|---|
| 3D-GAPS | 좁은 간극 안의 입자 수송과 침식·재증착을 계산하는 몬테카를로 코드 |
| ERO | 플라즈마–벽 상호작용 몬테카를로 코드. 3D-GAPS가 ERO1.0의 소스와 데이터 파일 일부를 사용 |
| CXN | charge-exchange neutral, 전하교환 중성입자 |
| INJ | 입자 주입면. 예제에서는 손실 영역(`ST_LossRegion`) |
| PPS, PPC | particles per step(단계당 시험 입자 수), particles per cell(벽 칸당 시험 입자 수) |
| EM, AM, RM | 각각 energy model(에너지 모델), angular model(각도 모델), reflection model(반사 모델) |
| Esb | surface binding energy, 표면 결합 에너지(eV) |
| MD | molecular dynamics, 분자동역학 |
| HMM, ILT | homogeneous mixing model(균질 혼합 모델), interaction layer thickness(상호작용층 두께) |

## 1. 코드 개요 [매뉴얼, Matveev 2010 요약]

| 항목 | 내용 |
|---|---|
| 형상 | 실제 벽과 열린 면으로 체적을 정의하고, 열린 면을 지난 입자는 손실로 처리 |
| 입자 소스 | 면에서 방출하는 배경 플라즈마 소스, 표면 침식 소스, 위치·속도·종을 적은 외부 입자 목록 |
| 가중치 | 시험 입자 1개가 대표하는 실제 입자 수 = 입사 flux ÷ 시험 입자 수. 출력을 물리 flux로 바꾸는 환산 계수 |
| 벽 충돌 | 입사 종과 재료 조합별 반사계수에 따라 반사 또는 증착. 반사 각도는 cosine 분포가 기본이고 specular도 선택 가능 |
| 침식 | N_eroded = Y × Γ × A × Δt (Y는 미리 정한 수율, A는 면적, 표면 농도 c_i도 곱해짐) |
| 표면 조성 | 균질 혼합 모델(HMM). 상호작용층 두께(ILT)는 자유 매개변수이고 정상상태 농도는 ILT와 무관 |
| 시간 구조 | 시뮬레이션 시간 단계 Δt 약 0.1 s, 입자 궤적 적분 시간 단계는 10⁻⁷ s 미만 |
| 탄성 충돌 | 잔류 기체와의 충돌을 넣을 수 있고, 평균 자유 행로가 틈 폭보다 훨씬 길면 영향이 작음 |
| 출력 | 틈 안 각 면의 종별 증착량과 표면 농도의 2차원 분포 |

## 2. 빌드와 실행 [매뉴얼]

1. 폴더 구조: `ProjectDirectory/3dgaps/source` 아래에 3D-GAPS 소스, `ERO.DATA`, `ERO.LIM`을 둡니다.
2. 빌드: `source` 폴더에서 `make gcc`를 실행합니다. makefile에 전처리 정의 `-D _3DGAP`가 있어야 하며, 없으면 `make gcc "MyDf = -D _3DGAP"`로 넘깁니다.
3. 작업 폴더에는 세 파일이 필요합니다. 실행 파일 `gap.prg.gcc`, `ERO.DATA` 하위 폴더 경로를 적은 `MERLIN.CFG`, 파라미터 파일(예: `parfile.pf`)입니다.
4. 실행: `./gap.prg.gcc parfile.pf`. 날짜·시각과 `TaskName`으로 이름이 붙은 출력 폴더가 생기고, 사용한 파라미터 파일의 사본이 함께 저장됩니다.
5. 후처리: 저장소의 `3dgaps/matlab` 폴더에 있는 Matlab 스크립트가 형상, 궤적, 표면 조성을 읽습니다. 두 시간 단계 사이의 표면 조성 차이를 시간으로 나누어 변화율을 구하므로 정상상태를 전제합니다.

이 사용자의 서버에서 쓰는 실제 실행 형태는 다음과 같습니다 [세션]. 작업 폴더에 `gap.prg.gcc`, `MERLIN.CFG`, `cxn_tab.dat`, `input_*.pf`를 두고 `nohup ./gap.prg.gcc input_*.pf > run2000.log 2>&1`로 실행하며, 결과 폴더 `yymmdd_HHMMSS_ITER_<이름>/` 안에 `ITER_<이름>_stat.dat`와 하위 폴더의 단계 파일 `*_StNNN.m`이 생깁니다.

## 3. 단위 [매뉴얼]

| 양 | 단위 |
|---|---|
| 길이 | mm |
| 각도 | deg |
| 에너지 | eV |
| 질량 | amu |
| 속도 | sqrt(2·eV/amu) |
| 시간 | mm/sqrt(2·eV/amu). 시간 단위 1은 7.1987×10⁻⁸ s |

`Dflux`는 파라미터 파일 주석에 cm⁻² s⁻¹로 적혀 있고 [pf], FW17 실행에서 `stat.dat` 0단계 D의 `adone` 5.6945×10¹⁷이 Γ × 65 cm² × 1 s와 일치하여 `amount`는 원자 수이고 길이는 mm임이 확인되었습니다 [세션].

## 4. 전처리 정의(`const_gap.h`) [매뉴얼]

아래 기능은 `const_gap.h`의 전처리 정의로 켜고 끄며, 바꾼 뒤에는 다시 컴파일해야 합니다.

| 정의 | 기능 |
|---|---|
| `_CASE_CASTELLATION` | 기본 계산 사례. 매뉴얼이 일반 용도로 권장 |
| `_DEBUG_PRINT_GEOMETRY` | 정의한 표면 형상을 Matlab용 m 파일로 출력 |
| `_DEBUG_PRINT_PARTICLE` | 시험 입자 궤적을 파일로 출력 |
| `_TEST_LOST_OUT` | 계산 체적을 빠져나간 입자를 파일로 저장 |
| `_TEST_TRAP_OUT`, `_TEST_TRAP_OUT_SELECTIVE i` | 표면에 증착된 입자를 파일로 저장(i는 표면 번호) |
| `_TEST_RCOEF_OUT` | 종, 에너지, 표면별 반사계수 출력 |
| `_TEST_STAT_OUT` | 단계별 통계를 열 형식 파일로 출력 |
| `_FRACTIONAL_REFLECTION` | 반사계수가 0보다 크면 시험 입자를 항상 반사시키고 대표 원자 수를 줄이는 방식 |
| `_RARE_EVENTS_SPLITTING` | 지정한 표면에 닿은 시험 입자를 여러 개로 분할 |

상수 상한은 `MAX_SRC_NUM = 9`(소스 수), `MAX_ELEM_NUM = 5`(종 수)입니다 [매뉴얼].

## 5. 파라미터 파일 구조 [매뉴얼, [pf]로 보강]

파라미터 파일은 `keyword = value` 형식이고, 앞에서 정의한 변수는 `@변수명`으로 불러 씁니다. `#` 뒤는 주석입니다. SECTION 04는 원래부터 없습니다 [매뉴얼]. 아래 "예제 값"은 매뉴얼 예제(ITER 제1벽 틈의 침식 시료)의 값입니다.

| SECTION | 내용 | 예제 값 [매뉴얼] |
|---|---|---|
| 00 변수 | 종 코드, 시험 입자 수, 배경 flux | PPS = 10000, PPC = 10, Dflux = 5e17 |
| 01 일반 | TaskName, 단계 수, 시간 단계, 침식 스위치 | number_of_steps = 100, simulation_time_step = 0.1 s, is_sputtering = 1 |
| 02 소스 | 주입면 INJ의 배경 소스 BG(D), 모든 표면의 물리 스퍼터링 소스 gblPHYS, 화학 침식 소스 gblCHEM | 소스 3개, flux 분포 FT_UNIFORM |
| 03 형상 | 표면 종류와 형상 정의, 표면별 위치·법선·칸 수·재료 | 표면 13개, 주입면 `ST_LossRegion`, 주기 경계 2개 |
| 05 원소 | 종별 코드, 질량(amu), 원자 수밀도(Å⁻³), 표면 결합 에너지 Esb(eV) | W 0.06306 Å⁻³, Esb 8.82 eV |
| 06 반사 | 반사계수 맞춤 계수, MD 데이터 파일 이름 | D의 A[0][0] = 0.5 |
| 07 모델 | 반사, 에너지, 각도 모델 | D 소스 mDbgn: RM_ERO, 주입 에너지 500 eV(EM_CTE), 주입 각도 AM_ISO, 반사 각도 AM_COS |

### 5.1 사용자의 FW17 파일에서 직접 확인한 줄 [pf]

| 항목 | 내용 |
|---|---|
| 형상 정의 | `<면>.geometry = @GT_PLANE`, `.type = @ST_*`, `.O`(원점), `.e[0]`(안쪽 법선), `.e[1]`, `.e[2]`, `.lim[1]`, `.lim[2]`(범위), `.m[1]`, `.m[2]`(칸 수), `.CR[0].ilayer/blayer.element[0].code`(재료) |
| 좌표 규칙 | 일반 평면은 `e1 = e2 × e0`, 주기 경계 평면은 `e2 = e0 × e1`, `tp.name`으로 짝을 지정, `tp.I = -1 1 -1` |
| 표면 종류 | `ST_LossRegion = -1`, `ST_Transparent = 0`, `ST_Normal = 1`, `ST_Reflection = 2`, `ST_Sticking = 3`, `ST_Periodic = 4` |
| 형상 종류 | `GT_PLANE = 1`, `GT_QUAD = 10`, `GT_CYLINDER = 2`, `GT_DISC = 3` |
| 소스 종류 | `ST_Background = 1`, `ST_Erosion = 2`, `ST_External = 3`, `ST_Global = 4` |
| 플럭스 종류 | `FT_UNIFORM = 0`, `FT_LOADFIT = 1`, `FT_AUTOSIM = 2`, `FT_GLOBAL = 4` |
| 입자 기원 | `PO_USER = 0`, `PO_PHYS = 1` |
| 종 하위 유형 | `typename[0..2] = blk, _bg, ephys`. `stat.dat`의 `subtype` 열에 해당 |
| SECTION 06 주석 | "any-on-any reflection coefficient depending on energy and incident angle. index [0] corresponds to energy-dependence, index [1] to angular-dependence"; "sputter yields in case no Eckstein or old ERO data available (0.0 as default)"; "defaults are 0.0 even if there is no corresponding line" |
| SECTION 05 주석 | "mass in a.m.u., atomic density in particles per cubic A, Esb in eV" |
| SECTION 07 주석 | "indicate which models to use for reflection if RM_EMD and RM_ERO cannot be applied" (Eref, Aref 줄 위) |

## 6. SECTION 07 줄별 해석

대상은 `input_gapFW17_TAB_FWP17_COS`로 재구성한 설정입니다(실제 파일과의 일치는 확인하지 못함). 상수 이름의 풀이는 매뉴얼에 정의가 없는 것(`particle_models.pdf`에 있음)이므로 대부분 [Inference] 또는 [Unverified]입니다.

### 6.1 모델 번호 정의

| 줄 | 해석 | 근거 |
|---|---|---|
| `EM_EXT = -3` | 외부 입자 목록(`ST_External` 소스)이 주는 에너지 | [매뉴얼: ST_External과 함께 EM_EXT, AM_EXT가 정의되어 있고 위치·속도·종을 적은 외부 입자 목록을 소스로 넣을 수 있음] |
| `EM_CTE = 0` | 상수 에너지. 값은 `*_value`에서 읽음 | [매뉴얼: "주입 에너지 500 eV 고정(EM_CTE)"], [pf: `mXsp.Einj_value = 10.0`] |
| `EM_MAX = 1`, `EM_THO = 2` | 각각 맥스웰 분포, Thompson 분포로 추정 | [Unverified: 이름에서 추정] |
| `EM_ERO = 3`, `EM_EMD = 4` | 각각 ERO 자료, MD 자료에서 얻는 에너지 | [Unverified: 이름에서 추정] |
| `EM_ARB = 5` | 사용자가 정하는 임의 분포 | [Unverified] |
| `EM_OLD = 6`, `EM_FRA = 7` | 이전 ERO 방식, 입사 에너지의 일정 비율로 추정 | [Unverified: `mDbgn.Eref_value = 0.3`, `mXsp.Eref_value = 0.3`과 함께 쓰이므로 비율일 가능성] |
| `EM_CXN = 8` | 내장 CXN 스펙트럼. 10~5000 eV에서 지수항 2개와 180 eV 부근 피크(라플라스 분포 척도 3 eV)를 선택 비율 0.833 / 0.095 / 0.072로 표본 추출 | [세션: `schedule.cpp` 판독] |
| `EM_TAB = 10` | 표 `cxn_tab.dat`에서 에너지를 추출. 이 빌드에 추가된 모델이며 로그에 `cxn_tab.dat 798 bins 31 - 12001 eV integral 8.76068e+19` 출력 | [세션: 소스 commit 0775419에 수정] |
| `AM_EXT = -3` | 외부 입자 목록의 각도 | [매뉴얼] |
| `AM_CTE = 10`, `AM_CTE1 = 11`, `AM_CTE2 = 12` | 상수 각도. 세 가지의 차이는 미확인 | [Unverified]. 값의 기준(법선 또는 표면)도 미확인(T1 탐사 케이스 P0, P90으로 확인) |
| `AM_ISO = 1` | 등방(isotropic) | [세션: `const_gap.h` 462행 주석]. 입체각 균일인지 면 통과 플럭스 기준인지는 미확인 |
| `AM_COS = 2` | 코사인 분포 | [세션: `const_gap.h` 463행 주석] |
| `AM_SPE = 3` | 거울 반사(specular) | [매뉴얼: 반사 각도는 cosine이 기본이고 specular도 선택 가능] |
| `AM_ARB = 5`, `AM_ERO = 6`, `AM_EMD = 7` | 임의 분포, ERO 자료, MD 자료 | [Unverified: 이름에서 추정] |
| `RM_CTE = 0` | 상수 반사계수 | [Unverified: 이름에서 추정] |
| `RM_FIT = 1` | 맞춤식 반사계수. SECTION 06의 `A[0][0]` 등 계수를 사용 | [pf: SECTION 06 주석], 상수항만 있을 때 상수가 되는지는 [Unverified] |
| `RM_ERO = 3` | ERO 반사 자료(반사계수와 반사 입자의 에너지·각도 분포) | [매뉴얼] |
| `RM_EMD = 4`, `RM_ARB = 5` | MD 자료, 임의 모델 | [Unverified: 이름에서 추정] |

### 6.2 모델 묶음(`mDef`, `mDbgn`, `mXsp`, `mBeD2ch`)

모델 묶음은 `*.RNmain_model`, `*.RNfall_model`(입자 반사계수 모델과 대체 모델), `*.Einj_model/value`, `*.Ainj_model/value`(주입 에너지·각도), `*.Eref_model/value`, `*.Aref_model/value`(반사 입자의 에너지·각도)로 구성됩니다. 소스 정의에서 `BG.[_d].models[1] = mDbgn`, `gblPHYS.[fe].models[2] = mXsp`처럼 번호와 함께 연결됩니다 [pf].

| 묶음 | 용도 | 줄별 해석 |
|---|---|---|
| `mDef` | 기본값(이 계산의 소스는 쓰지 않는 것으로 보임) | `RNmain = RNfall = RM_FIT`, `Einj = EM_CTE 10 eV`, `Ainj = AM_ISO 90`, `Eref = EM_OLD 0.0`, `Aref = AM_COS 90` [Inference] |
| `mDbgn` | INJ에서 들어오는 D 배경 중성입자(소스 BG) | 아래 표 |
| `mXsp` | 물리 스퍼터링으로 나온 Fe, Cu, W(소스 gblPHYS) | 아래 표 |
| `mBeD2ch` | 화학 침식으로 나온 BeD₂ | `is_chemical_erosion = 0`이므로 이번 계산에서는 쓰이지 않음 [Inference]. 주입 0.05 eV, AM_ISO, 반사 EM_CTE 0.05 eV, AM_SPE |

`mDbgn`의 줄별 해석(FWP17 COS 재구성 설정):

| 줄 | 값 | 해석 | 근거 |
|---|---|---|---|
| `RNmain_model` | `@RM_ERO` | D가 벽에 닿았을 때 반사 확률(입자 반사계수 R_N)을 ERO 자료에서 가져옴 | [매뉴얼] |
| `RNfall_model` | `@RM_FIT` | ERO 자료가 없는 조합에는 SECTION 06의 맞춤식(`[_d].segment[0][0].A[0][0] = 0.5`)을 씀 | [pf: SECTION 06 주석]. 대체 모델의 정확한 정의는 [Unverified] |
| `Einj_model`, `Einj_value` | `@EM_TAB`, 10.0 | 입사 에너지를 `cxn_tab.dat`에서 추출함. EM_TAB에서는 값 10.0이 쓰이지 않는 것으로 보임 | [세션], 값의 무시는 [Inference] |
| `Ainj_model`, `Ainj_value` | `@AM_COS`, 90.0 | 입사 각도를 코사인 분포로 추출함. 90은 최대 각도(반구 전체)로 추정 | [Unverified] |
| `Eref_model`, `Eref_value` | `@EM_OLD`, 0.3 | RM_ERO로 정할 수 없을 때 반사된 D의 에너지를 이전 방식과 계수 0.3으로 정함 | [pf: 줄 위 주석]. 계수의 의미는 [Unverified] |
| `Aref_model`, `Aref_value` | `@AM_COS`, 90.0 | 같은 경우에 반사 각도를 코사인 분포로 정함 | [pf: 주석], [매뉴얼: 반사 각도는 cosine이 기본] |

`mXsp`의 줄별 해석:

| 줄 | 값 | 해석 | 근거 |
|---|---|---|---|
| `RNmain_model`, `RNfall_model` | `@RM_FIT` | 스퍼터된 금속 원자의 반사 확률은 맞춤식을 씀. SECTION 06에서 Fe, Cu, `[_w]`의 `A[0][0] = 0.0`이므로 반사 없이 처음 닿는 벽에 정착함 | [pf], 정착은 [Inference] |
| `Einj_model`, `Einj_value` | `@EM_CTE`, 10.0 | 방출 에너지를 10 eV 상수로 둠. 실제 스퍼터 원자는 에너지 분포를 가지나 단순화함 | [pf], 단순화는 [Inference] |
| `Ainj_model`, `Ainj_value` | `@AM_COS`, 90.0 | 방출 각도를 코사인 분포로 둠 | [pf] |
| `Eref_model`, `Eref_value` | `@EM_FRA`, 0.3 | 반사 시 에너지 처리. 반사계수가 0이므로 이번 계산에서는 영향이 없음 | [Inference] |
| `Aref_model`, `Aref_value` | `@AM_COS`, 90.0 | 반사 각도를 코사인 분포로 둠. 반사가 없으므로 영향이 없음 | [Inference] |

### 6.3 이 설정이 가정하는 물리

| 가정 | 내용 | 근거 |
|---|---|---|
| 입사 중성입자 | INJ를 통과하는 D의 에너지는 `cxn_tab.dat`(FWP17의 SOLPS-ITER/EIRENE CXN 스펙트럼, 15 eV 구간 798개, 31~12001 eV)에서, 각도는 코사인 분포로 추출. 31 eV 미만과 12001 eV 초과는 버림. 구간 안은 균일 | [세션], [Inference] |
| 입사 각도 분포 | 등방 기체가 평면을 통과하는 플럭스는 코사인 법칙을 따르므로 INJ를 통과 플럭스로 보면 COS가 자연스러움 | [Inference] |
| 벽에서의 D | 입자 반사계수 R_N(E, θ)로 반사하고 나머지는 벽에 포획되어 계속 쌓임. 포화나 재방출은 모델에 없음 | [매뉴얼: 반사계수에 따라 반사 또는 증착], 포화 없음은 [Inference] |
| 반사된 D | 에너지와 각도는 ERO 자료로 정해짐. 자료가 없으면 `Eref`, `Aref`로 대체 | [매뉴얼], [pf] |
| 스퍼터링 | `is_sputtering = 1`, 화학 침식 없음(`is_chemical_erosion = 0`). 수율은 Eckstein 또는 ERO 자료에서 계산되고 `[_d]->[..].Y = 0.0`은 자료가 없을 때의 대체값 | [pf: 주석], 자료원은 [Unverified] |
| 스퍼터된 원자 | 10 eV 상수 에너지, 코사인 방출, 반사 없이 정착(재증착 가능) | [pf], [Inference] |
| 표면 조성 | 처음에는 순수 재료이고 재증착으로 다른 원소가 쌓이는 균질 혼합 모델 | [매뉴얼: HMM], [Inference] |
| 기체 충돌 | 파라미터 파일에 충돌 설정이 없으므로 꺼져 있다고 봄. 평균 자유 행로가 틈 폭보다 길면 영향이 작음 | [매뉴얼], 꺼짐은 [Inference] |
| 입자 궤적 | 시험 입자를 직선으로 추적하고 가중치로 실제 원자 수를 환산 | [매뉴얼] |
| 정상상태 | 침식률은 단계 사이 표면 조성 차이로 구하므로 정상상태를 전제 | [매뉴얼] |

## 7. 매뉴얼로 확인하지 못한 항목 [Unverified]

학습 계획 문서와 이후 세션에서 확인하지 못한 것으로 기록된 항목입니다.

- 병렬화 방식과 계산 소요 시간.
- 스퍼터링 수율 자료의 출처, 에너지·각도 의존 처리 방식, 시료면 입사 flux의 직접 출력 여부.
- 에너지, 각도, 반사 모델 각각의 정의와 에너지 스펙트럼 입력 방법(`3D-GAPS__particle_models.pdf`).
- `AM_ISO`의 방출 분포가 입체각 균일인지 코사인인지, `AM_CTE`의 각도 값 기준.
- `Dflux`의 시간 단위와 Matlab 스크립트가 주는 변화율의 단위. 후자는 FW17 세션에서 atoms/s로 확인되었음 [세션].
- 표면 유형 `ST_Sticking`, `ST_Reflection`, `ST_Transparent`의 동작. 매뉴얼이 설명을 생략했음 [매뉴얼]. T3 닫힘 탐사 케이스가 관찰로 확인하도록 설계되어 있음.
- 매뉴얼은 2021년 12월 판이므로 현재 저장소와 다른 부분이 있을 수 있음.
- 예제의 시료 중심 원판 `ProbeDisc0`은 주석에 1 cm로 적혀 있고 값은 반지름 0~1 mm임.

## 8. 참고 자료

- 학습 계획 문서: [3D-GAPS 5일 실전 학습 계획](https://claude.ai/artifact/G7br5RCuWQDHCpHW9oHgx8) (사용자 소유, 본인만 열 수 있음).
- Matveev 등 2010, Plasma Phys. Control. Fusion 52, 075007: 3D-GAPS 원 논문 [학습 계획 문서에서 본문 전체 확인으로 기록].
- Matveev 등 2014, Phys. Scr. T159, 014063: ITER divertor 틈 적용 예.
- 사용자가 제공한 `input_FW17.pf`, `input_gapFW17_panels.m`과 2026년 12월 12일 FW17 세션의 소스 판독 기록.
