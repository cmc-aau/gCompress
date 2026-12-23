//! The memory a process may use: the kernel's MemAvailable, and the limits of the control
//! group the process runs in (a Slurm job, a systemd unit, a container), which can be much
//! lower than what the machine has free (review U9). macOS has neither: there, half of the
//! installed memory counts as available.

use std::path::{Path, PathBuf};

/// Memory available to this process, in bytes: the smaller of MemAvailable and what is left
/// under the limits of its control group and the groups above it. `None` if neither can be read.
#[cfg(not(target_os = "macos"))]
pub fn available_memory() -> Option<u64> {
    let meminfo = std::fs::read_to_string("/proc/meminfo").ok();
    let avail = meminfo.as_deref().and_then(|m| m.lines().find_map(|l| l.strip_prefix("MemAvailable:"))).and_then(|v| v.trim().trim_end_matches("kB").trim().parse::<u64>().ok()).map(|kb| kb * 1024);
    let cgroup = std::fs::read_to_string("/proc/self/cgroup").ok().and_then(|c| cgroup_available(Path::new("/sys/fs/cgroup"), &c));
    match (avail, cgroup) {
        (Some(a), Some(c)) => Some(a.min(c)),
        (a, c) => a.or(c),
    }
}

/// Memory available to this process, in bytes: half of the installed memory, since macOS has no
/// simple figure for what is free. `None` if it cannot be read.
#[cfg(target_os = "macos")]
pub fn available_memory() -> Option<u64> {
    let out = std::process::Command::new("/usr/sbin/sysctl").args(["-n", "hw.memsize"]).output().ok()?;
    std::str::from_utf8(&out.stdout).ok()?.trim().parse::<u64>().ok().map(|b| b / 2)
}

/// The default memory budget: 80% of [`available_memory`].
pub fn default_budget() -> Option<u64> {
    available_memory().map(|a| a / 5 * 4)
}

/// The least memory left under the limits of the control group named in `proc_cgroup` (the text of
/// `/proc/self/cgroup`) and of every group above it, under the cgroup file system at `root`.
/// Version 2 (`0::/path`: `memory.max` and `memory.high`) and version 1 (the `memory`
/// controller's `memory.limit_in_bytes`) are read; "max" and version 1's huge "unlimited"
/// values are no limit. What the group's processes use already, such as another step of the
/// same Slurm job, is taken off, except for cached files, which the kernel drops when memory
/// is needed.
pub fn cgroup_available(root: &Path, proc_cgroup: &str) -> Option<u64> {
    let mut dirs: Vec<(PathBuf, &[&str], &str, [&str; 2])> = Vec::new();
    for line in proc_cgroup.lines() {
        let mut f = line.splitn(3, ':');
        let (Some(_), Some(controllers), Some(path)) = (f.next(), f.next(), f.next()) else { continue };
        let path = path.trim_start_matches('/');
        if controllers.is_empty() {
            // version 2: the unified hierarchy at the root
            dirs.push((root.join(path), &["memory.max", "memory.high"], "memory.current", ["inactive_file", "active_file"]));
        } else if controllers.split(',').any(|c| c == "memory") {
            dirs.push((root.join("memory").join(path), &["memory.limit_in_bytes"], "memory.usage_in_bytes", ["total_inactive_file", "total_active_file"]));
        }
    }
    let number = |p: PathBuf| std::fs::read_to_string(p).ok().and_then(|v| v.trim().parse::<u64>().ok());
    let mut lowest: Option<u64> = None;
    for (dir, files, usage, cached) in dirs {
        // the group, then each group above it up to the root of its hierarchy
        let mut d = Some(dir.as_path());
        while let Some(at) = d {
            if let Some(limit) = files.iter().filter_map(|f| number(at.join(f))).filter(|&v| v < 1 << 60).min() {
                let stat = std::fs::read_to_string(at.join("memory.stat")).unwrap_or_default();
                let files: u64 = stat.lines().filter_map(|l| l.split_once(' ')).filter(|(k, _)| cached.contains(k)).filter_map(|(_, v)| v.trim().parse::<u64>().ok()).sum();
                let used = number(at.join(usage)).unwrap_or(0).saturating_sub(files);
                let left = limit.saturating_sub(used);
                lowest = Some(lowest.map_or(left, |l| l.min(left)));
            }
            if at == root {
                break;
            }
            d = at.parent().filter(|p| p.starts_with(root));
        }
    }
    lowest
}

#[cfg(test)]
mod tests {
    use super::cgroup_available;

    #[test]
    fn limits_of_the_group_and_its_parents() {
        let dir = tempfile::tempdir().unwrap();
        let root = dir.path();
        let w = |p: &str, v: &str| {
            let p = root.join(p);
            std::fs::create_dir_all(p.parent().unwrap()).unwrap();
            std::fs::write(p, v).unwrap();
        };
        // version 2: a Slurm job under a parent with a lower high-water mark
        w("memory.max", "max\n");
        w("system.slice/slurmstepd.scope/memory.max", "max\n");
        w("system.slice/slurmstepd.scope/memory.high", "68719476736\n");
        w("system.slice/slurmstepd.scope/job_7/memory.max", "107374182400\n");
        w("system.slice/slurmstepd.scope/job_7/step_0/memory.max", "max\n");
        assert_eq!(cgroup_available(root, "0::/system.slice/slurmstepd.scope/job_7/step_0\n"), Some(68719476736));
        assert_eq!(cgroup_available(root, "0::/\n"), None);
        // what is in use comes off its own group's limit; cached files do not count as used
        w("system.slice/slurmstepd.scope/job_7/memory.current", "90000000000\n");
        w("system.slice/slurmstepd.scope/job_7/memory.stat", "anon 60000000000\nfile 30000000000\ninactive_file 20000000000\nactive_file 9000000000\nshmem 1000000000\n");
        assert_eq!(cgroup_available(root, "0::/system.slice/slurmstepd.scope/job_7/step_0\n"), Some(107374182400 - 61000000000));
        w("system.slice/slurmstepd.scope/memory.current", "99999999999\n");
        assert_eq!(cgroup_available(root, "0::/system.slice/slurmstepd.scope/job_7/step_0\n"), Some(0));
        // version 1: the memory controller's own hierarchy; "unlimited" is no limit
        w("memory/memory.limit_in_bytes", "9223372036854771712\n");
        w("memory/user.slice/memory.limit_in_bytes", "9223372036854771712\n");
        w("memory/user.slice/session-1.scope/memory.limit_in_bytes", "4294967296\n");
        let v1 = "12:pids:/user.slice/user-1.slice\n7:memory:/user.slice/session-1.scope\n1:name=systemd:/user.slice\n";
        assert_eq!(cgroup_available(root, v1), Some(4294967296));
        w("memory/user.slice/session-1.scope/memory.usage_in_bytes", "3000000000\n");
        w("memory/user.slice/session-1.scope/memory.stat", "cache 9\ninactive_file 1\ntotal_inactive_file 1500000000\ntotal_active_file 500000000\n");
        assert_eq!(cgroup_available(root, v1), Some(4294967296 - 1000000000));
        assert_eq!(cgroup_available(root, "7:cpu,memory:/user.slice\n"), None);
        assert_eq!(cgroup_available(root, "garbage"), None);
    }
}
