#!/usr/bin/env python3
"""Extract ground truth from a bag to TUM (geometry_msgs/TransformStamped or PoseWithCovarianceStamped/PoseStamped)."""
import sys, rosbag
bag, topic, out = sys.argv[1:4]
n = 0
with rosbag.Bag(bag) as b, open(out, "w") as f:
    for _, m, _ in b.read_messages(topics=[topic]):
        if hasattr(m, "transform"):
            t, q = m.transform.translation, m.transform.rotation
        else:
            p = m.pose.pose if hasattr(m.pose, "pose") else m.pose
            t, q = p.position, p.orientation
        f.write("%.9f %.6f %.6f %.6f %.9f %.9f %.9f %.9f\n" % (m.header.stamp.to_sec(), t.x, t.y, t.z, q.x, q.y, q.z, q.w))
        n += 1
print("[gt] %d poses from %s" % (n, topic))
