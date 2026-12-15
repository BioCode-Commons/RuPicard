"""Controlled compiler environment for every gate step that runs cargo or rustc.

preflight(root, env) runs before the first cargo call and refuses:
  - compiler and flag overrides in the caller's environment (RUSTFLAGS,
    CARGO_ENCODED_RUSTFLAGS, RUSTC_WRAPPER, RUSTC_WORKSPACE_WRAPPER, RUSTC,
    RUSTDOC, and their CARGO_BUILD_* / CARGO_TARGET_<triple>_* / CARGO_PROFILE_*
    configuration forms);
  - any .cargo/config or .cargo/config.toml in the repository or in any
    directory above it, except a repository-root .cargo/config.toml whose
    sha256 the lead pinned in layout/cargo-config.sha256; the root and every
    parent are examined by name first, and a `.cargo` directory or config
    file that is a symlink is refused wherever it is;
  - rust-toolchain files in the repository;
  - in the pinned configuration: `include` (it would read unpinned files) and
    '@' anywhere in a string, after splitting string-valued flags into
    arguments (a response file);
  - a toolchain other than the one pinned in layout/toolchain.tsv.

Session(root, name) then runs cargo as
  env -i PATH=<toolchain>/bin:/usr/bin:/bin HOME=<home> CARGO_HOME=<copy>
         CARGO_TARGET_DIR=<fresh dir> RUSTC=<pinned rustc> RUSTDOC=<pinned rustdoc>
         <pinned cargo> ...
Session runs the preflight itself before it creates anything, so no cargo
call can precede it. Nothing else from the caller's environment reaches cargo. CARGO_HOME is a
gate-owned copy, made fresh for every session, of the caller's registry index,
downloaded .crate files and git databases only: never a config file,
credentials, installed binaries or already-extracted sources. The target
directory is fresh too, so every unit is compiled (and printed by cargo -v)
in this session. Both live under <root>/target/gate/<name>/.
"""
import fcntl
import hashlib
import os
import pwd
import shutil
import stat
import subprocess

TOOLCHAIN_PIN = "layout/toolchain.tsv"
CONFIG_PIN = "layout/cargo-config.sha256"
REFUSED_ENV = frozenset("""
RUSTFLAGS CARGO_ENCODED_RUSTFLAGS RUSTC_WRAPPER RUSTC_WORKSPACE_WRAPPER RUSTC RUSTDOC
RUSTDOCFLAGS CARGO_ENCODED_RUSTDOCFLAGS RUSTC_BOOTSTRAP RUSTC_LINKER
""".split())
# cargo reads CARGO_<section>_<key> variables as configuration; these sections
# can change the compiler, its flags, the linker or the sources.
REFUSED_ENV_PREFIXES = ("CARGO_BUILD_", "CARGO_TARGET_", "CARGO_PROFILE_", "CARGO_HOST_", "CARGO_SOURCE_",
                        "CARGO_PATCH_", "CARGO_REGISTRIES_", "CARGO_UNSTABLE_")
ALLOWED_PREFIXED = frozenset(("CARGO_TARGET_DIR",))  # ignored: the gate owns the target directory
SYSTEM_PATH = "/usr/bin:/bin"


def home_dir():
    return pwd.getpwuid(os.getuid()).pw_dir


def sha256_file(p):
    with open(p, "rb") as f:
        return hashlib.sha256(f.read()).hexdigest()


def read_pin(root, rel):
    """Rows of a lead-owned pin file (tab or space separated, '#' comments)."""
    p = os.path.join(root, rel)
    if os.path.islink(p):
        raise OSError("%s is a symlink" % rel)
    with open(p, "rb") as f:
        text = f.read().decode("utf-8")
    return [line.split() for line in text.splitlines() if line.strip() and not line.lstrip().startswith("#")]


def env_errors(env):
    errs = []
    for k in sorted(env):
        if k in REFUSED_ENV:
            errs.append("environment: %s is set; the gate refuses compiler and flag overrides from the caller" % k)
        elif k.startswith(REFUSED_ENV_PREFIXES) and k not in ALLOWED_PREFIXED:
            errs.append("environment: %s is set; the gate refuses cargo configuration from the caller" % k)
    return errs


def config_errors(root):
    """Every .cargo/config* that a cargo run in root (or in any directory of the
    repository) could read, except the pinned root config.

    The repository root and every directory above it are examined explicitly,
    by name, before the repository walk: cargo reads <dir>/.cargo/config(.toml)
    of the directory it runs in and of every parent. A `.cargo` directory or a
    config file that is a symlink is refused wherever it is, because cargo would
    follow it."""
    errs = []
    real_root = os.path.realpath(root)
    try:
        pinned = {rel: sha for sha, rel in (r[:2] for r in read_pin(real_root, CONFIG_PIN))}
    except FileNotFoundError:
        pinned = {}
    except (OSError, UnicodeDecodeError, ValueError) as e:
        return ["cannot read %s: %s" % (CONFIG_PIN, e)]
    for rel in pinned:
        if rel != ".cargo/config.toml":
            errs.append("%s: only the repository's .cargo/config.toml can be approved, not %s" % (CONFIG_PIN, rel))
    # the repository root and every directory above it, up to the filesystem root
    d = real_root
    while True:
        errs += cargo_dir_errors(d, real_root, pinned)
        parent = os.path.dirname(d)
        if parent == d:
            break
        d = parent
    # inside the repository, anywhere (cargo run from a subdirectory reads them)
    for r, ds, fs in os.walk(real_root):
        if r == real_root:
            ds[:] = [d for d in ds if d not in (".git", "target")]
        else:
            errs += cargo_dir_errors(r, real_root, pinned)
        for d in ds:
            full = os.path.join(r, d)
            if os.path.islink(full) and d != ".cargo" and os.path.lexists(os.path.join(full, ".cargo")):
                errs.append("%s: symlinked directory with a .cargo inside; the gate refuses it" %
                            os.path.relpath(full, real_root))
        ds[:] = [d for d in ds if not os.path.islink(os.path.join(r, d)) and d != ".cargo"]
        for f in fs:
            if f in ("rust-toolchain", "rust-toolchain.toml"):
                errs.append("%s: toolchain override files are not allowed; the gate pins the toolchain in %s" % (
                    os.path.relpath(os.path.join(r, f), real_root), TOOLCHAIN_PIN))
    return errs


def cargo_dir_errors(d, real_root, pinned):
    """Refusals for <d>/.cargo: a symlink, or a config file that is not the pinned root config."""
    c = os.path.join(d, ".cargo")
    inside = d == real_root or d.startswith(real_root + os.sep)
    shown = os.path.relpath(c, real_root) if inside else c
    try:
        st = os.lstat(c)
    except FileNotFoundError:
        return []
    except OSError as e:
        return ["%s: cannot inspect: %s" % (shown, e)]
    if stat.S_ISLNK(st.st_mode):
        return ["%s is a symlink; cargo would read the configuration behind it, the gate refuses it" % shown]
    if not stat.S_ISDIR(st.st_mode):
        return ["%s is not a directory; the gate refuses it" % shown]
    errs = []
    for n in ("config", "config.toml"):
        p = os.path.join(c, n)
        if not os.path.lexists(p):
            continue
        rel = os.path.relpath(p, real_root)
        link = os.path.islink(p)
        if d == real_root and rel in pinned and not link and os.path.isfile(p) and sha256_file(p) == pinned[rel]:
            errs += pinned_config_errors(p)
            continue
        if not inside:
            errs.append("cargo config %s: outside the repository; cargo would read it, the gate refuses it%s" % (
                p, " (a symlink)" if link else ""))
        else:
            errs.append("cargo config %s: not approved (only a lead-pinned %s may exist)%s" % (
                rel, CONFIG_PIN, " (a symlink)" if link else ""))
    return errs


def pinned_config_errors(path):
    """The pinned root config is approved by its bytes alone, so it must not pull
    in other files: no `include`, and no '@' (a response-file argument) in any
    string, after splitting it into arguments the way cargo splits string-valued
    flags."""
    import tomllib
    errs = []
    try:
        with open(path, "rb") as f:
            data = tomllib.load(f)
    except (OSError, UnicodeDecodeError, tomllib.TOMLDecodeError) as e:
        return ["cargo config %s: cannot parse: %s" % (path, e)]
    if "include" in data:
        errs.append("cargo config %s: `include` is not allowed; only the pinned file's own bytes are approved" % path)

    def walk(v, where):
        if isinstance(v, str):
            for arg in v.split():
                if arg.startswith("@"):
                    errs.append("cargo config %s: %s is a response file (%s)" % (path, where, arg))
                elif "@" in arg:
                    errs.append("cargo config %s: %s has '@' in the argument %s; refused anywhere in a string" % (
                        path, where, arg))
        elif isinstance(v, list):
            for i, x in enumerate(v):
                walk(x, "%s[%d]" % (where, i))
        elif isinstance(v, dict):
            for k, x in v.items():
                walk(x, "%s.%s" % (where, k) if where else k)
    walk(data, "")
    return errs


def toolchain(root):
    """(bin dir, pin dict) of the pinned toolchain; raises OSError if it is absent."""
    rows = read_pin(root, TOOLCHAIN_PIN)
    pin = {r[0]: " ".join(r[1:]) for r in rows if len(r) >= 2}
    for k in ("release", "commit-hash", "host", "cargo"):
        if k not in pin:
            raise OSError("%s: missing %s" % (TOOLCHAIN_PIN, k))
    base = os.path.join(home_dir(), ".rustup", "toolchains")
    for name in ("%s-%s" % (pin["release"], pin["host"]), "stable-%s" % pin["host"]):
        d = os.path.join(base, name, "bin")
        if os.path.isfile(os.path.join(d, "rustc")) and os.path.isfile(os.path.join(d, "cargo")):
            return d, pin
    raise OSError("pinned toolchain %s for %s not installed under %s" % (pin["release"], pin["host"], base))


def toolchain_errors(root):
    try:
        tc, pin = toolchain(root)
    except (OSError, UnicodeDecodeError) as e:
        return ["toolchain: %s" % e]
    env = {"PATH": tc + ":" + SYSTEM_PATH, "HOME": home_dir()}
    errs = []
    p = subprocess.run(["/usr/bin/env", "-i"] + ["%s=%s" % kv for kv in env.items()] + [os.path.join(tc, "rustc"), "-vV"],
                       capture_output=True, text=True)
    got = dict(line.split(": ", 1) for line in p.stdout.splitlines() if ": " in line)
    for k in ("release", "commit-hash", "host"):
        if got.get(k) != pin[k]:
            errs.append("toolchain: rustc %s is %r, pinned %r" % (k, got.get(k), pin[k]))
    p = subprocess.run(["/usr/bin/env", "-i"] + ["%s=%s" % kv for kv in env.items()] + [os.path.join(tc, "cargo"), "-V"],
                       capture_output=True, text=True)
    if p.stdout.strip() != pin["cargo"]:
        errs.append("toolchain: %r, pinned %r" % (p.stdout.strip(), pin["cargo"]))
    return errs


def preflight(root, env=None):
    """All refusals that must happen before the first cargo call."""
    env = dict(os.environ if env is None else env)
    errs = env_errors(env) + config_errors(root)
    if errs:
        return errs  # nothing runs, not even rustc -vV
    return toolchain_errors(root)


def _plain_dir(path):
    """mkdir -p that refuses symlinks and non-directories on the way."""
    parts = os.path.abspath(path).split(os.sep)
    cur = os.sep
    for p in parts[1:]:
        cur = os.path.join(cur, p)
        try:
            st = os.lstat(cur)
        except FileNotFoundError:
            os.mkdir(cur)
            continue
        if not stat.S_ISDIR(st.st_mode):
            raise OSError("%s is not a plain directory" % cur)


class Refused(OSError):
    """The preflight refused the environment; no cargo call may run."""


class Session:
    """A fresh gate-owned CARGO_HOME and target directory under <root>/target/gate/<name>.
    Entering it runs the preflight first and raises Refused if it fails."""

    def __init__(self, root, name, env=None):
        self.root = os.path.realpath(root)
        self.name = name
        caller = dict(os.environ if env is None else env)
        self.caller = caller
        self.source_home = caller.get("CARGO_HOME") or os.path.join(home_dir(), ".cargo")
        self.tc, _ = toolchain(self.root)
        self.base = os.path.join(self.root, "target", "gate")
        self.dir = os.path.join(self.base, name)
        self.cargo_home = os.path.join(self.dir, "cargo-home")
        self.target = os.path.join(self.dir, "target")
        self.rustc = os.path.join(self.tc, "rustc")
        self._lock = None

    def __enter__(self):
        errs = preflight(self.root, self.caller)
        if errs:
            raise Refused("preflight refused the environment:\n" + "\n".join(errs))
        _plain_dir(self.base)
        self._lock = open(os.path.join(self.base, ".lock-" + self.name), "w")
        fcntl.flock(self._lock, fcntl.LOCK_EX)
        if os.path.lexists(self.dir):
            if os.path.islink(self.dir) or not os.path.isdir(self.dir):
                raise OSError("%s is not a plain directory" % self.dir)
            shutil.rmtree(self.dir)
        os.mkdir(self.dir)
        os.mkdir(self.cargo_home)
        os.mkdir(self.target)
        for sub in (("registry", "index"), ("registry", "cache"), ("git", "db")):
            src = os.path.join(self.source_home, *sub)
            if os.path.isdir(src):
                shutil.copytree(src, os.path.join(self.cargo_home, *sub), symlinks=False)
        return self

    def __exit__(self, *a):
        if self._lock:
            self._lock.close()

    def env(self):
        return {
            "PATH": self.tc + ":" + SYSTEM_PATH,
            "HOME": home_dir(),
            "CARGO_HOME": self.cargo_home,
            "CARGO_TARGET_DIR": self.target,
            "RUSTC": self.rustc,
            "RUSTDOC": os.path.join(self.tc, "rustdoc"),
        }

    def argv(self, args):
        return (["/usr/bin/env", "-i"] + ["%s=%s" % kv for kv in self.env().items()] +
                ["/usr/bin/nice", "-n", "10", os.path.join(self.tc, "cargo")] + list(args))

    def cargo(self, args):
        return subprocess.run(self.argv(args), capture_output=True, text=True, cwd=self.root)


def cargo_output(root, name, args, env=None):
    """Run one cargo command in a fresh session; raise RuntimeError on failure."""
    with Session(root, name, env) as s:
        p = s.cargo(args)
    if p.returncode != 0:
        raise RuntimeError("cargo %s failed:\n%s" % (" ".join(args), p.stderr.strip()))
    return p.stdout
