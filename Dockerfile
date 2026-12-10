# SFUISE (RAL 2023, "Continuous-Time Ultra-Wideband-Inertial Fusion") - headless replication image.
#
# Build:
#   docker build --progress=plain -t osrr/kit-isas__sfuise:demo .
# Default demo (bundled ISAS-Walk1/2/3 ToA bags, ~12 MB, no download):
#   docker run --rm --cpus=3 --name osrr_sfuise -e ROS_DOMAIN_ID=382 osrr/kit-isas__sfuise:demo
# UTIL (TDoA) sequences: extract the UTIL release (dataset.7z, 1.86 GB,
# https://github.com/utiasDSL/util-uwb-dataset/releases) to <util> so that <util>/dataset/flight-dataset exists, then:
#   docker run --rm --cpus=3 --name osrr_sfuise -e ROS_DOMAIN_ID=382 -v <util>:/util:ro -v <out>:/out \
#     osrr/kit-isas__sfuise:demo /opt/demo/run_demo.sh util const1-trial1-tdoa2 const2-trial3-tdoa3
# UTIL toolbox ESKF baseline on the same sequences (csv files, prints its own position RMSE):
#   docker run --rm --cpus=3 -v <util>:/util:ro osrr/kit-isas__sfuise:demo /opt/demo/run_eskf.sh const1-trial1-tdoa2
# Env: RATE (rosbag play rate, default 1.0), OUT (results dir, default /out),
#      ROS_MASTER_URI port = 11300+ROS_DOMAIN_ID.
# Output: per-sequence evo APE RMSE (unaligned, as in the paper; and SE(3)-aligned), final line
#   [demo] RESULT: PASS|FAIL
FROM ros:noetic-ros-base-focal

ENV DEBIAN_FRONTEND=noninteractive
RUN apt-get update && apt-get install -y --no-install-recommends \
        libsuitesparse-dev libeigen3-dev \
        ros-noetic-cmake-modules ros-noetic-tf ros-noetic-nav-msgs ros-noetic-sensor-msgs \
        ros-noetic-geometry-msgs ros-noetic-visualization-msgs ros-noetic-rosbag \
        python3-catkin-tools python3-pip curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*
# pinned for Python 3.8 (unpinned evo pulls a numpy that breaks Ubuntu's scipy)
RUN pip3 install --no-cache-dir "numpy==1.23.5" "scipy==1.10.1" "pandas==2.0.3" "scikit-learn==1.3.2" \
        "pyquaternion==0.9.9" "matplotlib==3.7.5" "evo==1.25.2" "rosbags==0.9.16"
# UTIL toolbox ESKF baseline (scripts/estimation + scripts/utility), pinned commit
RUN mkdir -p /opt/util-toolbox && curl -sSL https://github.com/learnsyslab/util-uwb-dataset/archive/fef243ab3ac88674542e53c4282f8f5a52e0d1e9.tar.gz \
    | tar xz -C /opt/util-toolbox --strip-components=1 --wildcards '*/scripts/estimation/*' '*/scripts/utility/*'

WORKDIR /catkin_ws
COPY cf_msgs     src/SFUISE/cf_msgs
COPY isas_msgs   src/SFUISE/isas_msgs
COPY sfuise_msgs src/SFUISE/sfuise_msgs
COPY sfuise      src/SFUISE/sfuise
RUN . /opt/ros/noetic/setup.sh && catkin init && catkin config --extend /opt/ros/noetic \
    && catkin build -j3 --no-status sfuise
COPY dataset /data/isas-walk
COPY docker  /opt/demo
RUN chmod +x /opt/demo/*.sh /opt/demo/*.py
CMD ["/opt/demo/run_demo.sh", "isas"]
