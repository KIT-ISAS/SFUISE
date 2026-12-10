#!/bin/bash
# Headless SFUISE demo: for each sequence start EstimationInterface+SplineFusion, play the bag,
# record the estimate (sampled at ground-truth stamps), evaluate with evo APE (position RMSE).
# Usage: run_demo.sh isas [Walk1 Walk2 Walk3]
#        run_demo.sh util <seq> [<seq> ...]      (needs UTIL extracted at /util, i.e. /util/dataset/flight-dataset)
set -u
MODE=${1:-isas}; shift || true
RATE=${RATE:-1.0}
OUT=${OUT:-/out}; mkdir -p "$OUT"
source /opt/ros/noetic/setup.bash; source /catkin_ws/devel/setup.bash
export ROS_DOMAIN_ID=${ROS_DOMAIN_ID:-382}
PORT=$((11300 + ROS_DOMAIN_ID))
export ROS_MASTER_URI=http://localhost:$PORT ROS_HOSTNAME=localhost
roscore -p $PORT > "$OUT/roscore.log" 2>&1 &
ROSCORE=$!; sleep 4
CFG=/catkin_ws/src/SFUISE/sfuise/config
declare -A PAPER=([Walk1]=0.117 [Walk2]=0.094 [Walk3]=0.094)
SUMMARY=(); FAIL=0

run_seq() {  # name bag config gt_topic [anchor_path]
  local name=$1 bag=$2 cfg=$3 gtt=$4 anchor=${5:-none}
  echo "==== [$name] bag=$bag rate=$RATE"
  [ -f "$bag" ] || { echo "[demo] missing $bag"; FAIL=1; SUMMARY+=("$name: missing bag"); return; }
  roslaunch /opt/demo/launch/sfuise_headless.launch config:=$cfg anchor_path:=$anchor > "$OUT/$name.nodes.log" 2>&1 &
  local L=$!; sleep 4
  python3 /opt/demo/record_traj.py "$OUT/$name.est.tum" > "$OUT/$name.rec.log" 2>&1 &
  local REC=$!; sleep 2
  local t0=$(date +%s.%N)
  rosbag play -q -r $RATE "$bag" > /dev/null 2>&1
  local t1=$(date +%s.%N)
  sleep 5
  kill -INT $REC; wait $REC
  kill -INT $L; wait $L 2>/dev/null
  cat "$OUT/$name.rec.log" | grep record
  local dur=$(python3 -c "import rosbag;b=rosbag.Bag('$bag');print('%.1f'%(b.get_end_time()-b.get_start_time()))")
  echo "[demo] $name: bag duration ${dur}s, playback wall time $(python3 -c "print('%.1f'%($t1-$t0))")s at rate $RATE; load: $(cut -d' ' -f1-3 /proc/loadavg)"
  python3 /opt/demo/bag_gt.py "$bag" "$gtt" "$OUT/$name.gt.tum"
  if [ ! -s "$OUT/$name.est.tum" ]; then echo "[demo] $name: no estimate"; FAIL=1; SUMMARY+=("$name: no estimate"); return; fi
  local r0 r1
  r0=$(evo_ape tum "$OUT/$name.gt.tum" "$OUT/$name.est.tum" --pose_relation trans_part 2>&1 | awk '/rmse/{print $2}')
  r1=$(evo_ape tum "$OUT/$name.gt.tum" "$OUT/$name.est.tum" --pose_relation trans_part -a 2>&1 | awk '/rmse/{print $2}')
  local ref=${PAPER[$name]:-}
  local line="$name: APE RMSE pos unaligned=${r0:-NA} m, SE3-aligned=${r1:-NA} m${ref:+, paper=$ref m}"
  echo "[demo] $line"; SUMMARY+=("$line")
  # PASS criterion: SE(3)-aligned position RMSE < 0.5 m (ISAS-Walk ground truth is in the VIVE frame,
  # the estimate in the UWB-anchor frame, so only the aligned value is comparable there)
  python3 -c "import sys; sys.exit(0 if '${r1}' and float('${r1}')<0.5 else 1)" || FAIL=1
}

if [ "$MODE" = isas ]; then
  SEQS=("$@"); [ ${#SEQS[@]} -eq 0 ] && SEQS=(Walk1 Walk2 Walk3)
  for s in "${SEQS[@]}"; do
    n=${s#Walk}
    run_seq $s /data/isas-walk/ISAS-Walk$n.bag $CFG/config_test_isas-walk$n.yaml /vive/transform/tracker_1_ref
  done
else
  FD=/util/dataset/flight-dataset
  for s in "$@"; do
    c=${s%%-*}
    run_seq $s $FD/rosbag-data/$c/$s.bag $CFG/config_test_util.yaml /pose_data $FD/survey-results/anchor_${c}_survey.txt
  done
fi
kill $ROSCORE; wait $ROSCORE 2>/dev/null
echo "==== summary"; printf '%s\n' "${SUMMARY[@]}"
[ $FAIL -eq 0 ] && echo "[demo] RESULT: PASS" || echo "[demo] RESULT: FAIL"
