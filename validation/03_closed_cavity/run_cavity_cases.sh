#!/usr/bin/env bash
# 닫힌 공동 검증 케이스를 서버에서 차례로 실행하고 erosion_rate.py로 면별 표를 만든다.
#
# 약어: INJ 주입면, pf 3D-GAPS 입력 파일.
#
# 준비: input_closedcavity.m이 만든 input_cav_*.pf와 cases.csv가 이 스크립트와 같은 폴더에 있어야 한다.
#       닫힌 공동 시험은 cxn_tab.dat를 쓰지 않지만 실행 폴더에 있어야 하는 파일이므로 복사한다.
#       SRC 폴더에는 gap.prg.gcc, MERLIN.CFG, cxn_tab.dat이 있어야 한다.
#
# 사용법
#   ./run_cavity_cases.sh                  # cases.csv의 모든 케이스
#   ./run_cavity_cases.sh P0 P90           # 지정한 케이스만
#   SRC=~/codes/runs_gapFW17/FWP17 RUNS=~/codes/runs_cavity JOBS=4 ./run_cavity_cases.sh
#
# 환경 변수(기본값)
#   SRC      실행 파일과 설정 파일이 있는 폴더 (~/codes/runs_gapFW17/FWP17)
#   RUNS     결과를 모을 폴더 (./runs)
#   CASES    cases.csv 경로 (./cases.csv)
#   EROSION  erosion_rate.py 경로 (~/codes/erosion_rate.py)
#   A, B     erosion_rate.py에 넘길 단계 구간 (5, 20)
#   JOBS     동시에 실행할 케이스 수 (1)
#   FORCE    1이면 이미 끝난 케이스도 다시 실행 (0)
set -u
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SRC="${SRC:-$HOME/codes/runs_gapFW17/FWP17}"
export RUNS="${RUNS:-$PWD/runs}"
export CASES="${CASES:-$PWD/cases.csv}"
export EROSION="${EROSION:-$HOME/codes/erosion_rate.py}"
export A="${A:-5}" B="${B:-20}" FORCE="${FORCE:-0}" PFDIR="$(dirname "$CASES")"
JOBS="${JOBS:-1}"

for f in gap.prg.gcc MERLIN.CFG cxn_tab.dat; do
  [ -e "$SRC/$f" ] || { echo "오류: $SRC/$f 가 없습니다. SRC를 확인하십시오." >&2; exit 2; }
done
[ -f "$CASES" ] || { echo "오류: $CASES 가 없습니다. MATLAB에서 input_closedcavity를 먼저 실행하십시오." >&2; exit 2; }

if [ "$#" -gt 0 ]; then names=("$@"); else mapfile -t names < <(tail -n +2 "$CASES" | cut -d, -f1); fi

run_one() {
  local n="$1" d="$RUNS/$1" pf="input_cav_$1.pf"
  [ -f "$PFDIR/$pf" ] || { echo "[$n] 입력 파일 $PFDIR/$pf 가 없습니다"; return 1; }
  if [ "$FORCE" != 1 ] && ls "$d"/*_ITER_cav_"$n"/ITER_cav_"$n"_stat.dat >/dev/null 2>&1 && [ -f "$d/surf.csv" ]; then
    echo "[$n] 이미 끝남, 건너뜀 (FORCE=1이면 다시 실행)"; return 0
  fi
  rm -rf "$d"; mkdir -p "$d"
  cp "$PFDIR/$pf" "$SRC/gap.prg.gcc" "$SRC/MERLIN.CFG" "$SRC/cxn_tab.dat" "$d"/
  echo "[$n] 실행 시작 $(date +%H:%M:%S)"
  ( cd "$d" && ./gap.prg.gcc "$pf" > run.log 2>&1 )
  if ! tail -n 5 "$d/run.log" | grep -q "Executed successfully"; then
    echo "[$n] 비정상 종료. 로그 끝부분:"; tail -n 8 "$d/run.log"; return 1
  fi
  local outer inner
  outer="$(ls -d "$d"/*_ITER_cav_"$n" 2>/dev/null | tail -n 1)"
  inner="$outer/ITER_cav_$n"
  python3 "$EROSION" "$inner" "$A" "$B" --pf "$d/$pf" --csv "$d/surf.csv" > "$d/surf.txt" 2>&1 \
    || echo "[$n] 경고: erosion_rate.py가 실패했습니다. $d/surf.txt 를 확인하십시오 (stat.dat만으로 C1~C4 점검은 가능)"
  echo "[$n] 끝 $(date +%H:%M:%S)"
}
export -f run_one

printf '%s\n' "${names[@]}" | xargs -P "$JOBS" -I{} bash -c 'run_one {}'

echo
echo "판정 명령:"
echo "  python3 -I $HERE/cavity_check.py batch --cases $CASES --runs $RUNS"
