#!/usr/bin/env python3
"""Collect the SFUISE estimate (marginalized part + final window, both sampled at ground-truth stamps
by EstimationInterface) and write it as TUM on SIGINT/shutdown. Also logs the backend's average runtime."""
import sys, rospy
from nav_msgs.msg import Path
from sfuise_msgs.msg import Estimate

out = sys.argv[1]
state = {"old": [], "win": [], "rt": None, "nest": 0}

def cb_old(m): state["old"] = m.poses
def cb_win(m): state["win"] = m.poses
def cb_est(m):
    state["rt"] = m.runtime.data; state["nest"] += 1

def dump():
    poses = list(state["old"])
    last = poses[-1].header.stamp.to_nsec() if poses else -1
    poses += [p for p in state["win"] if p.header.stamp.to_nsec() > last]
    with open(out, "w") as f:
        for p in poses:
            q, t = p.pose.orientation, p.pose.position
            f.write("%.9f %.6f %.6f %.6f %.9f %.9f %.9f %.9f\n" % (p.header.stamp.to_sec(), t.x, t.y, t.z, q.x, q.y, q.z, q.w))
    print("[record] wrote %d poses to %s; spline windows=%d; avg backend runtime per window=%s ms"
          % (len(poses), out, state["nest"], state["rt"]), flush=True)

rospy.init_node("traj_recorder", disable_signals=False)
rospy.Subscriber("/EstimationInterface/bspline_optimization_old", Path, cb_old, queue_size=10)
rospy.Subscriber("/EstimationInterface/bspline_optimization_window", Path, cb_win, queue_size=10)
rospy.Subscriber("/SplineFusion/est_window", Estimate, cb_est, queue_size=100)
rospy.on_shutdown(dump)
rospy.spin()
