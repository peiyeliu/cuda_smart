#!/usr/bin/env bash
# tests of cpus.sh on made-up cgroup trees / status files and under a real affinity restriction. Exit 1 on any failure.
cd "$(dirname "$0")"; T=$(mktemp -d); trap 'rm -rf "$T"' EXIT; fail=0
printf 'Cpus_allowed_list:\t0-223\n' > $T/s224; printf 'Cpus_allowed_list:\t0-3,8,10-12\n' > $T/s8
check() {   # check <name> <expected U> <expected source> <env...>
  local name=$1 want=$2 src=$3; shift 3
  local out got s; out=$(env "$@" bash cpus.sh); got=$(sed -n 's/^cpus=//p' <<<"$out"); s=$(sed -n 's/^cpus_source=//p' <<<"$out")
  if [ "$got" = "$want" ] && [ "$s" = "$src" ]; then echo "ok   $name: $got ($s)"; else echo "FAIL $name: got $got ($s), want $want ($src)"; echo "$out"; fail=1; fi
}
echo "0::/" > $T/p2; mkdir -p $T/v2 $T/e; echo "800000 100000" > $T/v2/cpu.max
H="PROC_STATUS=$T/s224"
check "v2 quota at root" 8 cgroup_quota CGROUP_ROOT=$T/v2 PROC_CGROUP=$T/p2 $H VCPUS=28
check "--vcpus below the quota" 6 vcpus_argument CGROUP_ROOT=$T/v2 PROC_CGROUP=$T/p2 $H VCPUS=6
echo "max 100000" > $T/v2/cpu.max
check "host shows 224, no quota: --vcpus decides" 28 vcpus_argument CGROUP_ROOT=$T/v2 PROC_CGROUP=$T/p2 $H VCPUS=28
echo "250000 100000" > $T/v2/cpu.max
check "v2 fractional quota floors" 2 cgroup_quota CGROUP_ROOT=$T/v2 PROC_CGROUP=$T/p2 $H VCPUS=28
echo "0::/a/b" > $T/p3; mkdir -p $T/n/a/b; echo "max 100000" > $T/n/cpu.max; echo "600000 100000" > $T/n/a/cpu.max; echo "max 100000" > $T/n/a/b/cpu.max
check "v2 quota on a parent group" 6 cgroup_quota CGROUP_ROOT=$T/n PROC_CGROUP=$T/p3 $H VCPUS=28
printf '4:cpu,cpuacct:/docker/x\n0::/\n' > $T/p1; mkdir -p "$T/v1/cpu,cpuacct/docker/x"; echo 700000 > "$T/v1/cpu,cpuacct/docker/x/cpu.cfs_quota_us"; echo 100000 > "$T/v1/cpu,cpuacct/docker/x/cpu.cfs_period_us"
check "v1 quota" 7 cgroup_quota CGROUP_ROOT=$T/v1 PROC_CGROUP=$T/p1 $H VCPUS=28
mkdir -p $T/v1b/cpu; echo 300000 > $T/v1b/cpu/cpu.cfs_quota_us; echo 100000 > $T/v1b/cpu/cpu.cfs_period_us
check "v1 quota at the mount" 3 cgroup_quota CGROUP_ROOT=$T/v1b PROC_CGROUP=$T/p1 $H VCPUS=28
echo -1 > $T/v1b/cpu/cpu.cfs_quota_us
check "v1 unlimited" 28 vcpus_argument CGROUP_ROOT=$T/v1b PROC_CGROUP=$T/p1 $H VCPUS=28
check "affinity list with gaps" 8 affinity CGROUP_ROOT=$T/e PROC_CGROUP=$T/p2 PROC_STATUS=$T/s8 VCPUS=28
out=$(VCPUS=22 taskset -c 0-7 bash cpus.sh | sed -n 's/^cpus=//p'); [ "$out" = 8 ] && echo "ok   real machine, taskset -c 0-7, --vcpus 22: 8" || { echo "FAIL taskset: $out"; fail=1; }
VCPUS= bash cpus.sh >/dev/null 2>&1 && { echo "FAIL missing VCPUS accepted"; fail=1; } || echo "ok   refuses without VCPUS"
# exact fixtures asked for by the <worker-P> (28-vCPU values, "no limit" cases, missing files); quota field checked as well
quota() {   # quota <name> <expected cgroup_quota_cpus> <env...>
  local name=$1 want=$2; shift 2; local got; got=$(env "$@" bash cpus.sh | sed -n 's/^cgroup_quota_cpus=//p')
  if [ "$got" = "$want" ]; then echo "ok   $name: quota $got"; else echo "FAIL $name: quota $got, want $want"; fail=1; fi
}
mkdir -p $T/f2 $T/f1/cpu $T/none; printf '0::/\n' > $T/pf2; printf '4:cpu,cpuacct:/\n' > $T/pf1
echo "2800000 100000" > $T/f2/cpu.max;  quota 'v2 cpu.max "2800000 100000"' 28 CGROUP_ROOT=$T/f2 PROC_CGROUP=$T/pf2 PROC_STATUS=$T/s224 VCPUS=200
echo "max 100000" > $T/f2/cpu.max;      quota 'v2 cpu.max "max 100000"' none CGROUP_ROOT=$T/f2 PROC_CGROUP=$T/pf2 PROC_STATUS=$T/s224 VCPUS=200
echo -1 > $T/f1/cpu/cpu.cfs_quota_us; echo 100000 > $T/f1/cpu/cpu.cfs_period_us
quota 'v1 cfs_quota_us -1' none CGROUP_ROOT=$T/f1 PROC_CGROUP=$T/pf1 PROC_STATUS=$T/s224 VCPUS=200
echo 2800000 > $T/f1/cpu/cpu.cfs_quota_us
quota 'v1 2800000 / 100000' 28 CGROUP_ROOT=$T/f1 PROC_CGROUP=$T/pf1 PROC_STATUS=$T/s224 VCPUS=200
quota 'missing files' none CGROUP_ROOT=$T/none PROC_CGROUP=$T/does_not_exist PROC_STATUS=$T/s224 VCPUS=200
exit $fail
