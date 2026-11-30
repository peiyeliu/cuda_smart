#!/usr/bin/env bash
# usable cores U of this process (exp-008 v3): the smallest of
#   - the scheduler affinity (Cpus_allowed_list = os.sched_getaffinity),
#   - the tightest cgroup CPU quota along the process's cgroup path (v2 cpu.max, v1 cfs quota / period), rounded down, if one is set,
#   - the vCPU count on the provider's pod page, given by the person who runs the script (env VCPUS).
# The host's CPU count is not used. Writes key=value lines; the last line is cpus=<U>.
# CGROUP_ROOT / PROC_CGROUP / PROC_STATUS exist only to test the parsing on made-up files.
set -uo pipefail
R=${CGROUP_ROOT:-/sys/fs/cgroup}; PC=${PROC_CGROUP:-/proc/self/cgroup}; PS=${PROC_STATUS:-/proc/self/status}
case ${VCPUS:-} in ''|*[!0-9]*|0) echo "VCPUS (the pod page's vCPU count) must be a positive integer" >&2; exit 1;; esac
aff=$(awk '$1=="Cpus_allowed_list:" { n=0; k=split($2,a,","); for(i=1;i<=k;i++){ m=split(a[i],r,"-"); n+= (m==2? r[2]-r[1]+1 : 1) } print n }' "$PS")
case $aff in ''|*[!0-9]*|0) echo "cannot read the CPU affinity from $PS" >&2; exit 1;; esac
quota=none; qfile=none
consider() {   # consider <quota_us> <period_us> <file>
  case $1 in ''|max|-1|*[!0-9]*) return;; esac
  case $2 in ''|0|*[!0-9]*) return;; esac
  local n=$(( $1 / $2 )); [ "$n" -lt 1 ] && n=1
  if [ "$quota" = none ] || [ "$n" -lt "$quota" ]; then quota=$n; qfile=$3; fi
}
walk() {       # walk <mount dir> <relative cgroup path> <v2|v1>: the group and every parent up to the mount
  local base=$1 p=${2%/} kind=$3 q per d
  while :; do
    d=$base$p
    if [ "$kind" = v2 ] && [ -r "$d/cpu.max" ]; then read -r q per < "$d/cpu.max"; consider "$q" "$per" "$d/cpu.max"; fi
    if [ "$kind" = v1 ] && [ -r "$d/cpu.cfs_quota_us" ]; then consider "$(cat "$d/cpu.cfs_quota_us")" "$(cat "$d/cpu.cfs_period_us" 2>/dev/null)" "$d/cpu.cfs_quota_us"; fi
    [ -z "$p" ] && break
    p=${p%/*}
  done
}
v2path=$(awk -F: '$1=="0" && $2=="" {print $3}' "$PC" 2>/dev/null | head -1)
v1path=$(awk -F: '$2 ~ /(^|,)cpu(,|$)/ {print $3}' "$PC" 2>/dev/null | head -1)
walk "$R" "${v2path:-}" v2
for m in "$R/cpu" "$R/cpu,cpuacct" "$R/cpuacct,cpu"; do [ -d "$m" ] && walk "$m" "${v1path:-}" v1; done
u=$aff; src=affinity
if [ "$quota" != none ] && [ "$quota" -lt "$u" ]; then u=$quota; src=cgroup_quota; fi
if [ "$VCPUS" -lt "$u" ]; then u=$VCPUS; src=vcpus_argument; fi
printf 'affinity=%s\ncgroup_quota_cpus=%s\ncgroup_quota_file=%s\nvcpus_argument=%s\ncpus_source=%s\ncpus=%s\n' "$aff" "$quota" "$qfile" "$VCPUS" "$src" "$u"
