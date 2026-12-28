#!/bin/bash
#
# Functions for the model job written by runner.py. The job sources this file
# after it has loaded RegCM_Env and calls, in this order:
#
#   check_node                       node report, stack limit
#   check_network                    switch of each node (report only)
#   check_stack MODE BINARY          libraries and build type of the model
#   check_filesystem DIR             parallel: file system, pool, usable OSTs
#   stripe_dir DIR                   parallel: Lustre layout of the output
#   set_io_hints DIR                 parallel: ROMIO driver and hints
#   set_binding                      ranks to cores, GPUs and network cards
#   mpirun "${MPIRUN_ARGS[@]}" $RANK_WRAPPER BINARY NAMELIST
#   report_layout DIR                parallel: layout of the files written
#
# Each setting is applied only if the system supports it; the job log tells
# what was applied and what was skipped. A function returns 1 if the job must
# stop. Variables read from the job: STRIPE_SIZE, STRIPE_POOL, AGGREGATORS,
# RCM_ASYNC_OUTPUT_GB.

SETUP_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
MPIRUN_ARGS=()
RANK_WRAPPER=""

say() { echo "[job_setup] $*"; }
stop() { echo "[job_setup] ERROR: $*" >&2; return 1; }

# One CPU for each physical core this job may use, as "NUMA CPU" lines.
core_list() {
  local allowed
  allowed=$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)
  lscpu -p=CPU,CORE,SOCKET,NODE | awk -F, -v list="$allowed" '
    BEGIN { n = split(list, r, ",")
            for (i = 1; i <= n; i++) {
              m = split(r[i], e, "-"); if (m == 1) e[2] = e[1]
              for (c = e[1] + 0; c <= e[2] + 0; c++) ok[c] = 1 } }
    /^#/ { next }
    ($1 in ok) && !(($2, $3) in seen) { seen[$2, $3] = 1; print $4 + 0, $1 }'
}

# InfiniBand cards with an active port, as "NAME NUMA" lines.
active_cards() {
  local c
  for c in /sys/class/infiniband/*; do
    grep -qs ACTIVE "$c"/ports/1/state || continue
    grep -qs InfiniBand "$c"/ports/1/link_layer || continue
    echo "${c##*/} $(cat "$c"/device/numa_node)"
  done
}

has_gpu() { command -v nvidia-smi >/dev/null && nvidia-smi -L 2>/dev/null | grep -q GPU; }

check_node() {
  # The NVIDIA build keeps large automatic arrays on the stack.
  ulimit -s unlimited 2>/dev/null || say "stack limit stays at $(ulimit -s) kB"
  say "node $(hostname): $(core_list | wc -l) cores for this job," \
      "$(core_list | cut -d' ' -f1 | sort -u | wc -l) NUMA nodes," \
      "$(awk '/MemTotal/ {printf "%.0f", $2/1048576}' /proc/meminfo) GB memory"
  has_gpu && nvidia-smi --query-gpu=index,name,driver_version,pci.bus_id \
      --format=csv,noheader | sed 's/^/[job_setup] GPU /'
  active_cards | sed 's/^/[job_setup] InfiniBand card and NUMA node: /'
  return 0
}

check_network() {
  local n s all=""
  for n in $(scontrol show hostnames "$SLURM_JOB_NODELIST" 2>/dev/null); do
    s=$(scontrol show topology node="$n" 2>/dev/null |
        sed -n 's/^SwitchName=\([^ ]*\) Level=1 .*/\1/p' | head -1)
    [ -n "$s" ] || { say "network topology not available"; return 0; }
    say "node $n is on switch $s"
    all="$all $s"
  done
  say "switches used by this job: $(echo $all | tr ' ' '\n' | sort -u | wc -l)"
}

# Sets MPI_KIND (intel, openmpi, other), MPI_LIBS and IO_BUILD.
check_stack() {
  local mode=$1 bin=$2 libs missing mpi prefix nc d flags=""
  [ -x "$bin" ] || { stop "no executable $bin"; return 1; }
  command -v mpirun >/dev/null || { stop "RegCM_Env provides no mpirun"; return 1; }

  libs=$(ldd "$bin")
  missing=$(echo "$libs" | awk '/not found/ {print $1}')
  # Login nodes have no GPU driver.
  [ -n "$CHECK_ON_LOGIN" ] && missing=$(echo "$missing" | grep -v '^libcuda\.so')
  [ -z "$missing" ] || { stop "libraries not found:" $missing; return 1; }

  prefix=$(cd "$(dirname "$(command -v mpirun)")/.." && pwd -P)
  mpi=$(echo "$libs" | awk '$1 ~ /^libmpi\.so/ {print $3}')
  if [ -z "$mpi" ]; then
    say "WARNING: the model does not use a shared MPI library, not checked"
    MPI_KIND=other MPI_LIBS=""
  else
    mpi=$(readlink -f "$mpi")
    case $mpi in
      "$prefix"/*) ;;
      *) stop "the model uses $mpi, but mpirun belongs to $prefix"; return 1 ;;
    esac
    MPI_LIBS="$mpi $(ls "$prefix"/lib*/openmpi/mca_io_romio*.so 2>/dev/null)"
    if grep -aqF 'Intel(R) MPI' "$mpi"; then MPI_KIND=intel
    elif [ -x "$prefix/bin/ompi_info" ]; then MPI_KIND=openmpi
    else MPI_KIND=other; fi
  fi
  say "MPI: $MPI_KIND, $prefix"
  echo "$libs" | awk '$1 ~ /^lib(pnetcdf|netcdf|netcdff|hdf5)\.so/ {print "[job_setup] library", $3}'

  if grep -aq RCM_ASYNC_OUTPUT_GB "$bin"; then IO_BUILD=async
  elif echo "$libs" | grep -q 'libpnetcdf\.so'; then IO_BUILD=pnetcdf
  else IO_BUILD=netcdf; fi
  say "I/O mode: $mode, model build: $IO_BUILD"

  case $mode in
    async)
      [ $IO_BUILD = async ] ||
        { stop "I/O mode async needs a model built with --enable-async-netcdf"; return 1; } ;;
    parallel)
      [ $IO_BUILD = pnetcdf ] && return 0
      [ $IO_BUILD = async ] &&
        { stop "RegCM5 does not support async and parallel output together"; return 1; }
      nc=$(echo "$libs" | awk '$1 ~ /^libnetcdf\.so/ {print $3}')
      nc=$(dirname "$nc")/../bin/nc-config
      [ -x "$nc" ] || nc=nc-config
      [ "$($nc --has-parallel4 2>/dev/null)" = yes ] ||
        { stop "parallel output needs PnetCDF or a netCDF library with parallel HDF5"; return 1; }
      # Without NETCDF4_HDF5 every rank would create the same file.
      for d in "$(dirname "$bin")" "$(dirname "$(readlink -f "$bin")")"; do
        [ -f "$d/../Makefile" ] || continue
        flags=$(grep -m1 '^AM_CPPFLAGS *=' "$d/../Makefile"); break
      done
      case $flags in
        *-DNETCDF4_HDF5*|*-DPNETCDF_IN_NETCDF*) ;;
        "") say "WARNING: build options unknown. Do not use parallel output if the" \
                "model was built with --enable-cdf5 and without --enable-pnetcdf" ;;
        *) stop "this build writes no parallel output: configure with --enable-pnetcdf"
           return 1 ;;
      esac
      say "WARNING: PnetCDF not available, output goes through netCDF-4 and parallel HDF5." \
          "This build stopped responding at the first output file in a test with HDF5 1.14.3" \
          "and Intel MPI 2021.12. Prefer a build with --enable-pnetcdf" ;;
  esac
  return 0
}

# Sets ON_LUSTRE, STRIPE_POOL and AGGREGATORS.
check_filesystem() {
  local dir=$1 type fs osts=0
  AGGREGATORS=${AGGREGATORS:-$SLURM_JOB_NUM_NODES}
  FS_TYPE=$(stat -f -c %T "$dir")
  ON_LUSTRE=""
  say "file system of $dir: $FS_TYPE"
  [ "$FS_TYPE" = lustre ] && command -v lfs >/dev/null || return 0
  ON_LUSTRE=yes
  fs=$(lfs getname "$dir"); fs=${fs%% *}; fs=${fs%-*}
  [ -n "$STRIPE_POOL" ] || STRIPE_POOL=$(lfs getstripe -p -d "$dir" 2>/dev/null | awk 'NF {print $1; exit}')
  # A target with a problem (degraded, read only, full) has a flag as 7th field.
  osts=$(lfs df ${STRIPE_POOL:+-p "$fs.$STRIPE_POOL"} "$dir" 2>/dev/null |
         awk '/\[OST:/ && NF == 6 {n++} END {print n + 0}')
  say "Lustre $fs, pool ${STRIPE_POOL:-none}: $osts usable OSTs"
  [ "$osts" -gt 0 ] || { stop "no usable OST in pool ${STRIPE_POOL:-none}"; return 1; }
  if [ "$AGGREGATORS" -gt "$osts" ]; then
    say "aggregators reduced from $AGGREGATORS to $osts, the number of usable OSTs"
    AGGREGATORS=$osts
  fi
}

stripe_dir() {
  local dir=$1
  [ -n "$ON_LUSTRE" ] || { say "no striping: $dir is not on Lustre"; return 0; }
  ls "$dir"/*.nc >/dev/null 2>&1 &&
    say "files already in $dir keep their layout, new files get the layout below"
  if lfs setstripe -c "$AGGREGATORS" -S "${STRIPE_SIZE:-1M}" \
       ${STRIPE_POOL:+-p "$STRIPE_POOL"} "$dir"; then
    say "layout of $dir: $AGGREGATORS stripes of ${STRIPE_SIZE:-1M}, pool ${STRIPE_POOL:-none}"
  else
    say "WARNING: lfs setstripe failed, $dir keeps its layout"
  fi
}

# Two phase I/O with one aggregator on each node (more only if AGGREGATORS
# exceeds the nodes).
set_io_hints() {
  local dir=$1 driver=ufs romio per_node v
  per_node=$(( (AGGREGATORS + SLURM_JOB_NUM_NODES - 1) / SLURM_JOB_NUM_NODES ))
  [ -n "$ON_LUSTRE" ] && [ -n "$MPI_LIBS" ] && grep -aqs 'LUSTRE:' $MPI_LIBS && driver=lustre

  if [ "$FS_TYPE" = nfs ]; then
    driver="chosen by the MPI library"     # NFS needs the locks of its own driver
  elif [ $MPI_KIND = intel ]; then
    # Versions before 2021.12 may know only the names with EXTRA.
    v=I_MPI_FILESYSTEM
    grep -aqF $v ${MPI_LIBS%% *} || v=I_MPI_EXTRA_FILESYSTEM
    export $v=on ${v}_FORCE=$driver
  elif [ $driver = lustre ] && grep -aqs ROMIO_FSTYPE_FORCE $MPI_LIBS; then
    export ROMIO_FSTYPE_FORCE=lustre:
  fi
  if [ $MPI_KIND = openmpi ]; then
    romio=$(ompi_info 2>/dev/null | sed -n 's/.*MCA io: \(romio[0-9]*\) .*/\1/p' | head -1)
    if [ -n "$romio" ]; then export OMPI_MCA_io=$romio
    else say "WARNING: this Open MPI has no ROMIO, the hints have no effect"; fi
  fi

  export ROMIO_PRINT_HINTS=1
  if [ $IO_BUILD = pnetcdf ] && [ $MPI_KIND != openmpi ]; then
    export PNETCDF_HINTS="romio_cb_read=enable;romio_cb_write=enable;cb_nodes=$AGGREGATORS;cb_config_list=*:$per_node"
    say "PNETCDF_HINTS=$PNETCDF_HINTS"
  else
    # ROMIO itself reads hints only from a file. Only PnetCDF reads a variable,
    # and the ROMIO of Open MPI ignores the hints which PnetCDF passes to it.
    export ROMIO_HINTS=$dir/romio_hints.$SLURM_JOB_ID
    printf '%s\n' "romio_cb_read enable" "romio_cb_write enable" \
      "cb_nodes $AGGREGATORS" "cb_config_list *:$per_node" > "$ROMIO_HINTS"
    say "ROMIO_HINTS=$ROMIO_HINTS: $(paste -sd';' "$ROMIO_HINTS")"
  fi
  say "ROMIO driver: $driver${romio:+, component $romio}"
}

# Sets MPIRUN_ARGS and RANK_WRAPPER.
set_binding() {
  local tasks=${SLURM_NTASKS_PER_NODE%%(*} cpus=${SLURM_CPUS_PER_TASK:-1} v nvml core got list first
  [ "${OMP_NUM_THREADS:-1}" -gt "$cpus" ] && cpus=$OMP_NUM_THREADS
  MPIRUN_ARGS=(-n "$SLURM_NTASKS")
  if [ $MPI_KIND = openmpi ]; then
    for v in ROMIO_HINTS ROMIO_PRINT_HINTS ROMIO_FSTYPE_FORCE RCM_ASYNC_OUTPUT_GB; do
      [ -n "${!v}" ] && MPIRUN_ARGS+=(-x "$v")
    done
  fi

  if has_gpu; then
    # UCC of HPC-X needs this symbol and aborts at start without it.
    if [ $MPI_KIND = openmpi ] && ompi_info 2>/dev/null | grep -q 'MCA coll: ucc'; then
      nvml=$(PATH=$PATH:/sbin ldconfig -p | awk '/libnvidia-ml\.so\.1/ {print $NF; exit}')
      if grep -aqs nvmlDeviceGetGpuFabricInfoV "$nvml"; then
        say "UCC: $nvml has nvmlDeviceGetGpuFabricInfoV, no change"
      elif [ -z "$OMPI_MCA_coll" ]; then
        export OMPI_MCA_coll=^ucc
        say "UCC: disabled, $nvml lacks nvmlDeviceGetGpuFabricInfoV"
      fi
    fi
    if command -v numactl >/dev/null; then
      # bind_rank.sh binds each rank, so mpirun must not.
      case $MPI_KIND in
        openmpi) MPIRUN_ARGS+=(--bind-to none) ;;
        intel) export I_MPI_PIN=0 ;;
      esac
      export BIND_CORES=$cpus BIND_TASKS=$tasks BIND_UCX=""
      ldd ${MPI_LIBS%% *} 2>/dev/null | grep -q libucp && BIND_UCX=yes
      [ $MPI_KIND = openmpi ] && MPIRUN_ARGS+=(-x BIND_CORES -x BIND_TASKS -x BIND_UCX)
      RANK_WRAPPER=$SETUP_DIR/bind_rank.sh
      say "binding: $RANK_WRAPPER, $cpus cores for each rank"
    else
      say "binding: numactl not found, GPUs are not assigned to ranks"
    fi
  elif [ $MPI_KIND = openmpi ]; then
    MPIRUN_ARGS+=(--map-by "ppr:$tasks:node:PE=$cpus" --bind-to core)
    say "binding: Open MPI, $cpus cores for each rank"
  elif [ $MPI_KIND = intel ] && [ "$cpus" = 1 ]; then
    # Some installations ignore I_MPI_PIN_PROCESSOR_LIST: ask for the last core.
    core=$(core_list | tail -1 | cut -d' ' -f2)
    got=$(I_MPI_PIN_PROCESSOR_LIST=$core timeout 60 mpirun -n 1 \
          grep Cpus_allowed_list /proc/self/status 2>/dev/null | awk '{print $2}')
    if [ "$got" = "$core" ]; then
      # Even share of the ranks for each NUMA node. The first rank of a node is
      # its aggregator, so the NUMA node of the network card comes first.
      first=$(active_cards | awk 'NR == 1 {print $2}')
      list=$(core_list | awk -v tasks="$tasks" -v first="${first:-0}" '
        !($1 in n) { id[++k] = $1 } { cpu[$1, ++n[$1]] = $2 }
        END { for (i = 1; i <= k; i++) if (id[i] == first) f = i
              if (!f) f = 1
              for (i = 0; i < k; i++) {
                m = id[(f - 1 + i) % k + 1]
                q = int(tasks / k) + (i < tasks % k)
                for (j = 1; j <= q && j <= n[m]; j++) printf "%s%s", s++ ? "," : "", cpu[m, j] } }')
      if [ "$(echo "$list" | tr ',' '\n' | wc -l)" = "$tasks" ]; then
        export I_MPI_PIN_PROCESSOR_LIST=$list
        say "binding: I_MPI_PIN_PROCESSOR_LIST=$list"
      else
        say "binding: default of Intel MPI (ranks do not fit evenly on the NUMA nodes)"
      fi
    else
      say "binding: default of Intel MPI, I_MPI_PIN_PROCESSOR_LIST is ignored here"
    fi
  else
    say "binding: default of the MPI library"
  fi
  [ -n "$RCM_ASYNC_OUTPUT_GB" ] && say "async output queue: $RCM_ASYNC_OUTPUT_GB GB"
  return 0
}

report_layout() {
  local f
  [ -n "$ON_LUSTRE" ] || return 0
  for f in $(ls -S "$1"/*.nc 2>/dev/null | head -5); do
    say "written: ${f##*/}, $(stat -c %s "$f") bytes," \
        "$(lfs getstripe -c "$f") stripes of $(lfs getstripe -S "$f") bytes," \
        "pool $(lfs getstripe -p "$f")"
  done
}
