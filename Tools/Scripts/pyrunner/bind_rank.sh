#!/bin/bash
#
# Start one MPI rank on a GPU node: bind_rank.sh PROGRAM [ARGUMENTS]
#
# Gives the rank one GPU, the InfiniBand card nearest to that GPU and
# BIND_CORES cores with local memory. set_binding in job_setup.sh sets
# BIND_CORES, BIND_TASKS (ranks on this node) and BIND_UCX. mpirun must not
# bind the ranks itself (Open MPI: --bind-to none, Intel MPI: I_MPI_PIN=0).

rank=${OMPI_COMM_WORLD_LOCAL_RANK:-${MPI_LOCALRANKID:-$SLURM_LOCALID}}
[ -n "$rank" ] || { echo "bind_rank.sh: local rank unknown" >&2; exit 1; }

IFS=, read -ra gpus <<< "${CUDA_VISIBLE_DEVICES:-$(nvidia-smi --query-gpu=index --format=csv,noheader | paste -sd,)}"
gpu=${gpus[rank]}
[ -n "$gpu" ] || { echo "bind_rank.sh: no GPU for local rank $rank, ${#gpus[@]} on this node" >&2; exit 1; }

# PCI address 00000000:1D:00.0 of nvidia-smi is 0000:1d:00.0 in /sys.
bus=$(nvidia-smi -i "$gpu" --query-gpu=pci.bus_id --format=csv,noheader | tr 'A-F' 'a-f')
dev=/sys/bus/pci/devices/${bus#0000}
path=$(readlink -f "$dev")

# The nearest card shares the longest part of the PCI path with the GPU.
card="" best=-1
for c in /sys/class/infiniband/*; do
  grep -qs ACTIVE "$c"/ports/1/state || continue
  grep -qs InfiniBand "$c"/ports/1/link_layer || continue
  IFS=/ read -ra a <<< "$path"
  IFS=/ read -ra b <<< "$(readlink -f "$c"/device)"
  n=0
  while [ -n "${a[n+1]}" ] && [ "${a[n+1]}" = "${b[n+1]}" ]; do n=$((n+1)); done
  [ $n -gt $best ] && { best=$n; card=${c##*/}; }
done

# Physical cores this job may use, those of the NUMA node of the GPU first.
# If all ranks fit on the near cores, each rank gets its share of them.
numa=$(cat "$dev"/numa_node 2>/dev/null)
allowed=$(awk '/Cpus_allowed_list/ {print $2}' /proc/self/status)
cores=$(lscpu -p=CPU,CORE,SOCKET,NODE | awk -F, -v list="$allowed" -v numa="${numa:--1}" \
    -v rank="$rank" -v want="${BIND_CORES:-1}" -v tasks="${BIND_TASKS:-1}" '
  BEGIN { n = split(list, r, ",")
          for (i = 1; i <= n; i++) {
            m = split(r[i], e, "-"); if (m == 1) e[2] = e[1]
            for (c = e[1] + 0; c <= e[2] + 0; c++) ok[c] = 1 } }
  /^#/ { next }
  ($1 in ok) && !(($2, $3) in seen) {
    seen[$2, $3] = 1; all[++na] = $1; if ($4 == numa) near[++nn] = $1 }
  END { fits = (nn >= want * tasks); s = rank * want
        for (i = s + 1; i <= s + want; i++) {
          c = fits ? near[i] : all[i]
          if (c != "") { printf "%s%s", k++ ? "," : "", c } } }')
[ -n "$cores" ] || { echo "bind_rank.sh: no core for local rank $rank" >&2; exit 1; }

export CUDA_VISIBLE_DEVICES=$gpu
export NVCOMPILER_ACC_DEVICE_TYPE=${NVCOMPILER_ACC_DEVICE_TYPE:-nvidia}
export NVCOMPILER_ACC_DEVICE_NUM=${NVCOMPILER_ACC_DEVICE_NUM:-0}
export NVCOMPILER_ACC_POOL_SIZE=${NVCOMPILER_ACC_POOL_SIZE:-64GB}
export NVCOMPILER_ACC_POOL_THRESHOLD=${NVCOMPILER_ACC_POOL_THRESHOLD:-95}
export NVCOMPILER_ACC_POOL_ALLOC_MAXSIZE=${NVCOMPILER_ACC_POOL_ALLOC_MAXSIZE:-500MB}
if [ -n "$BIND_UCX" ] && [ -n "$card" ]; then
  export UCX_NET_DEVICES=${UCX_NET_DEVICES:-$card:1}
  export UCX_TLS=${UCX_TLS:-rc,cuda_copy,cuda_ipc,sm,self}
fi

echo "[bind_rank] $(hostname) local rank $rank: GPU $gpu, card ${UCX_NET_DEVICES:-default}, cores $cores, async queue ${RCM_ASYNC_OUTPUT_GB:-none}"
exec numactl --physcpubind="$cores" --localalloc "$@"
