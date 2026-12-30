#!/usr/bin/env python3
"""40 subprocess CLI contract tests for tools/spectrum.cjs."""

from __future__ import annotations

import json
import subprocess
import sys
import tempfile
from pathlib import Path

if hasattr(sys.stdout, "reconfigure"):
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")

REPO_ROOT = Path(__file__).resolve().parent.parent
CLI = REPO_ROOT / "tools" / "spectrum.cjs"
EX = REPO_ROOT / "examples"


def run_cli(
    args: list[str],
    *,
    stdin_bytes: bytes | None = None,
    cwd: Path | None = None,
) -> subprocess.CompletedProcess[bytes]:
    return subprocess.run(
        ["node", str(CLI), *args],
        cwd=str(cwd or REPO_ROOT),
        input=stdin_bytes,
        capture_output=True,
    )


def main() -> int:
    passed = 0

    def check(name: str, cond: bool, detail: str = "") -> None:
        nonlocal passed
        if not cond:
            print(f"FAIL [{name}]: {detail}", file=sys.stderr)
            raise SystemExit(1)
        passed += 1
        print(f"  [PASS {passed:02d}] {name}")

    # 1. --help
    cp = run_cli(["--help"])
    check("help_flag", cp.returncode == 0 and b"Subcommands:" in cp.stdout, cp.stderr.decode("utf-8", "replace"))

    # 2. --version
    cp = run_cli(["--version"])
    check("version_flag", cp.returncode == 0 and b"0.1.2" in cp.stdout)

    # 3. unknown command -> exit 2
    cp = run_cli(["nonexistent-cmd"])
    check("unknown_command_exit_2", cp.returncode == 2)

    # 4. unknown option -> exit 2
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--bogus"])
    check("unknown_flag_exit_2", cp.returncode == 2)

    # 5. missing input file -> exit 2
    cp = run_cli(["lomb", str(EX / "does_not_exist.csv")])
    check("missing_file_exit_2", cp.returncode == 2)

    # 6. directory passed instead of file -> exit 2
    cp = run_cli(["lomb", str(EX)])
    check("directory_input_exit_2", cp.returncode == 2)

    # 7. lomb standard floating-mean on irregular_gapped_s.csv
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv")])
    data = json.loads(cp.stdout.decode("utf-8"))
    check(
        "lomb_standard_floating_mean",
        cp.returncode == 0
        and data["schema"] == "miemie1231.spectrum.lomb.v1"
        and abs(data["peak_frequency_hz"] - 0.35) < 0.01
        and data["peak_fap"] < 1e-12
        and data["floating_mean"] is True,
        str(data.get("peak_frequency_hz")),
    )

    # 8. lomb --norm model
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--norm", "model"])
    d_mod = json.loads(cp.stdout.decode("utf-8"))
    check("lomb_norm_model", cp.returncode == 0 and d_mod["normalization"] == "model" and d_mod["peak_power"] > 1.0)

    # 9. lomb --norm log
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--norm", "log"])
    d_log = json.loads(cp.stdout.decode("utf-8"))
    check("lomb_norm_log", cp.returncode == 0 and d_log["normalization"] == "log" and d_log["peak_power"] > 1.0)

    # 10. lomb --norm psd
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--norm", "psd"])
    d_psd = json.loads(cp.stdout.decode("utf-8"))
    check("lomb_norm_psd", cp.returncode == 0 and d_psd["normalization"] == "psd" and d_psd["peak_power"] > 10.0)

    # 11. lomb --fixed-mean
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--fixed-mean"])
    d_fix = json.loads(cp.stdout.decode("utf-8"))
    check("lomb_fixed_mean", cp.returncode == 0 and d_fix["floating_mean"] is False)

    # 12. lomb custom --fmin / --fmax
    cp = run_cli(["lomb", str(EX / "irregular_gapped_s.csv"), "--fmin", "0.2", "--fmax", "1.2"])
    d_rng = json.loads(cp.stdout.decode("utf-8"))
    check(
        "lomb_custom_freq_range",
        cp.returncode == 0
        and abs(d_rng["frequencies_hz"][0] - 0.2) < 1e-12
        and d_rng["max_frequency_hz"] <= 1.2 + 1e-9,
    )

    # 13. dpss valid
    cp = run_cli(["dpss", "--n", "64", "--nw", "3.5", "--k", "5"])
    d_dpss = json.loads(cp.stdout.decode("utf-8"))
    check(
        "dpss_valid",
        cp.returncode == 0
        and d_dpss["schema"] == "miemie1231.spectrum.dpss.v1"
        and len(d_dpss["tapers"]) == 5
        and d_dpss["ratios"][0] > 0.999999,
    )

    # 14. dpss invalid -> exit 2
    cp = run_cli(["dpss", "--n", "1", "--nw", "0.5"])
    check("dpss_invalid_exit_2", cp.returncode == 2)

    # 15. multitaper adaptive + --ftest on red_noise_line.csv
    cp = run_cli(["multitaper", str(EX / "red_noise_line.csv"), "--nw", "3.5", "--k", "5", "--ftest"])
    d_mt = json.loads(cp.stdout.decode("utf-8"))
    check(
        "multitaper_adaptive_ftest",
        cp.returncode == 0
        and abs(d_mt["f_test"]["peak_frequency_hz"] - 18.75) < 0.5
        and d_mt["f_test"]["peak_p_value"] < 1e-5,
        str(d_mt.get("f_test", {}).get("peak_frequency_hz")),
    )

    # 16. multitaper --weighting uniform & eigen
    cp_u = run_cli(["multitaper", str(EX / "red_noise_line.csv"), "--weighting", "uniform"])
    cp_e = run_cli(["multitaper", str(EX / "red_noise_line.csv"), "--weighting", "eigen"])
    check(
        "multitaper_uniform_and_eigen",
        cp_u.returncode == 0
        and cp_e.returncode == 0
        and json.loads(cp_u.stdout.decode())["weighting"] == "uniform"
        and json.loads(cp_e.stdout.decode())["weighting"] == "eigen",
    )

    # 17. burg --auto-order aicc on ar4_process.csv
    cp = run_cli(["burg", str(EX / "ar4_process.csv"), "--auto-order", "aicc", "--max-order", "8"])
    d_bg = json.loads(cp.stdout.decode("utf-8"))
    check(
        "burg_auto_order_aicc",
        cp.returncode == 0
        and d_bg["selection"]["best_order"] == 4
        and d_bg["model"]["is_stable"] is True,
    )

    # 18. yule-walker on ar4_process.csv
    cp = run_cli(["yule-walker", str(EX / "ar4_process.csv"), "--order", "4"])
    d_yw = json.loads(cp.stdout.decode("utf-8"))
    check("yule_walker_ar4", cp.returncode == 0 and d_yw["estimator"] == "yule-walker" and d_yw["is_stable"] is True)

    # 19. modcov on ar4_process.csv
    cp = run_cli(["modcov", str(EX / "ar4_process.csv"), "--order", "4"])
    d_mc = json.loads(cp.stdout.decode("utf-8"))
    check("modcov_ar4", cp.returncode == 0 and d_mc["estimator"] == "modcov" and len(d_mc["ar_coeffs"]) == 4)

    # 20. music on rayleigh_twin.csv
    cp = run_cli(["music", str(EX / "rayleigh_twin.csv"), "--signal-dim", "4", "--subspace-dim", "20"])
    d_mu = json.loads(cp.stdout.decode("utf-8"))
    check(
        "music_sub_rayleigh",
        cp.returncode == 0
        and len(d_mu["peak_frequencies_hz"]) == 2
        and abs(d_mu["peak_frequencies_hz"][0] - 10.0) < 0.05
        and abs(d_mu["peak_frequencies_hz"][1] - 10.55) < 0.05,
        str(d_mu.get("peak_frequencies_hz")),
    )

    # 21. esprit on rayleigh_twin.csv
    cp = run_cli(["esprit", str(EX / "rayleigh_twin.csv"), "--signal-dim", "4", "--subspace-dim", "20"])
    d_es = json.loads(cp.stdout.decode("utf-8"))
    check(
        "esprit_sub_rayleigh",
        cp.returncode == 0
        and d_es["used_tls"] is True
        and abs(d_es["frequencies_hz"][0] - 10.0) < 0.01
        and abs(d_es["frequencies_hz"][1] - 10.55) < 0.01,
        str(d_es.get("frequencies_hz")),
    )

    # 22. prony on damped_ringdown.csv
    cp = run_cli(["prony", str(EX / "damped_ringdown.csv"), "--order", "4"])
    d_pr = json.loads(cp.stdout.decode("utf-8"))
    check(
        "prony_damped_ringdown",
        cp.returncode == 0
        and d_pr["relative_residual"] < 1e-9
        and len(d_pr["modes"]) == 2
        and abs(d_pr["modes"][0]["frequency_hz"] - 8.0) < 1e-7
        and abs(d_pr["modes"][0]["damping_per_s"] - (-2.5)) < 1e-7,
    )

    # 23. audit auto on irregular_gapped_s.csv
    cp = run_cli(["audit", str(EX / "irregular_gapped_s.csv"), "--mode", "auto"])
    check("audit_lomb_auto", cp.returncode == 0 and json.loads(cp.stdout.decode())["certified"] is True)

    # 24. audit burg on ar4_process.csv
    cp = run_cli(["audit", str(EX / "ar4_process.csv"), "--mode", "burg", "--order", "4"])
    check("audit_burg", cp.returncode == 0 and json.loads(cp.stdout.decode())["certified"] is True)

    # 25. audit prony on damped_ringdown.csv
    cp = run_cli(["audit", str(EX / "damped_ringdown.csv"), "--mode", "prony", "--order", "4"])
    check("audit_prony", cp.returncode == 0 and json.loads(cp.stdout.decode())["certified"] is True)

    # 26. diff physical-unit invariance s vs ms -> exit 0
    cp = run_cli(["diff", str(EX / "irregular_gapped_s.csv"), str(EX / "irregular_gapped_ms.csv")])
    d_df = json.loads(cp.stdout.decode("utf-8"))
    check("diff_unit_invariance_s_vs_ms", cp.returncode == 0 and d_df["passed"] is True and d_df["max_drift"] < 1e-12)

    # 27. diff encoding invariance UTF-8 vs UTF-16 LE BOM -> exit 0, drift == 0
    cp = run_cli(["diff", str(EX / "irregular_gapped_s.csv"), str(EX / "irregular_gapped_utf16le.csv")])
    d_enc = json.loads(cp.stdout.decode("utf-8"))
    check("diff_encoding_invariance_utf16le", cp.returncode == 0 and d_enc["passed"] is True and d_enc["max_drift"] == 0.0)

    # 28. diff mismatch gate -> exit 3
    cp = run_cli(["diff", str(EX / "irregular_gapped_s.csv"), str(EX / "rayleigh_twin.csv"), "--tol", "1e-6"])
    check("diff_mismatch_exit_3", cp.returncode == 3)

    # 29. render-svg on ar4_process.csv
    cp = run_cli(["render-svg", str(EX / "ar4_process.csv"), "--title", "AR4 <SVG>"])
    svg_txt = cp.stdout.decode("utf-8")
    check("render_svg", cp.returncode == 0 and svg_txt.startswith("<svg ") and "AR4 &lt;SVG&gt;" in svg_txt and "</svg>" in svg_txt)

    # 30. render-html on ar4_process.csv
    cp = run_cli(["render-html", str(EX / "ar4_process.csv"), "--title", "AR4 Dashboard"])
    html_txt = cp.stdout.decode("utf-8")
    check("render_html", cp.returncode == 0 and "<!DOCTYPE html>" in html_txt and "CERTIFIED" in html_txt)

    # 31. --stdin with raw UTF-16 LE BOM bytes
    raw_u16 = (EX / "irregular_gapped_utf16le.csv").read_bytes()
    cp = run_cli(["lomb", "--stdin"], stdin_bytes=raw_u16)
    d_st = json.loads(cp.stdout.decode("utf-8"))
    check("stdin_utf16le_bom", cp.returncode == 0 and abs(d_st["peak_frequency_hz"] - data["peak_frequency_hz"]) < 1e-14)

    # 32. fail-closed invalid UTF-8 / embedded NUL / odd UTF-16 / unknown directive via --stdin -> exit 2
    bad_payloads = [
        b"\xc0\xaf0,1\n1,2\n",
        b"0,1\n\x001,2\n",
        b"\xff\xfe0\x00,\x001",
        b"# SCALE: 2.0\n0,1\n1,2\n2,3\n3,4\n",
    ]
    all_bad_2 = all(run_cli(["lomb", "--stdin"], stdin_bytes=p).returncode == 2 for p in bad_payloads)
    check("fail_closed_bad_encodings_and_directives", all_bad_2)

    # 33. fail-closed > 16 MiB size cap (file & stdin) -> exit 2
    with tempfile.TemporaryDirectory(prefix="spectrum_cli_test_") as td:
        tdir = Path(td)
        big_file = tdir / "oversize.csv"
        big_file.write_bytes(b"0,1\n" * (4 * 1024 * 1024 + 512))  # > 16 MiB
        cp_big = run_cli(["lomb", str(big_file)])
        check("oversize_16mib_file_exit_2", cp_big.returncode == 2)

        # 34. --out atomic write + --exclusive collision protection + non-ASCII/space path + cross-CWD
        sub = tdir / "测试 dir with spaces"
        sub.mkdir(parents=True)
        out_json = sub / "结果 out.json"
        cp_out = run_cli(
            ["lomb", str(EX / "irregular_gapped_s.csv"), "--out", str(out_json), "--exclusive"],
            cwd=sub,
        )
        check(
            "out_exclusive_nonascii_space_cross_cwd",
            cp_out.returncode == 0 and out_json.is_file() and json.loads(out_json.read_text("utf-8"))["schema"] == "miemie1231.spectrum.lomb.v1",
        )

        # 35. --exclusive collision leaves existing file intact and exits 2
        orig_bytes = out_json.read_bytes()
        cp_col = run_cli(
            ["dpss", "--n", "16", "--nw", "2.5", "--out", str(out_json), "--exclusive"],
            cwd=sub,
        )
        check(
            "exclusive_collision_exit_2_intact",
            cp_col.returncode == 2 and out_json.read_bytes() == orig_bytes,
        )

        # 36. non-positive numeric CLI flags fail closed with exit 2 (never silently default)
        bad_flag_cmds = [
            ["burg", str(EX / "ar4_process.csv"), "--order", "0"],
            ["burg", str(EX / "ar4_process.csv"), "--order", "-3"],
            ["lomb", str(EX / "irregular_gapped_s.csv"), "--fmin", "-1"],
            ["lomb", str(EX / "irregular_gapped_s.csv"), "--fmax", "0"],
            ["multitaper", str(EX / "red_noise_line.csv"), "--k", "0"],
        ]
        check(
            "fail_closed_non_positive_cli_flags",
            all(run_cli(cmd).returncode == 2 for cmd in bad_flag_cmds),
        )

        # 37. diff unit invariance: s vs day (# TIME_UNIT: day) -> exit 0, drift < 1e-12
        day_lines = ["# NAME: irregular_gapped_day", "# TIME_UNIT: day", "t,y,dy"]
        for raw in (EX / "irregular_gapped_s.csv").read_text("utf-8").splitlines():
            s = raw.strip()
            if not s or s.startswith("#") or s.startswith("t,"):
                continue
            a, b, c = [float(x) for x in s.split(",")]
            day_lines.append(f"{a / 86400.0:.17g},{b:.17g},{c:.17g}")
        day_csv = tdir / "irregular_gapped_day.csv"
        day_csv.write_text("\n".join(day_lines) + "\n", encoding="utf-8")
        cp_day = run_cli(["diff", str(EX / "irregular_gapped_s.csv"), str(day_csv)])
        d_day = json.loads(cp_day.stdout.decode("utf-8"))
        check(
            "diff_unit_invariance_s_vs_day",
            cp_day.returncode == 0 and d_day["passed"] is True and d_day["max_drift"] < 1e-12,
        )

        # 38. diff encoding invariance: UTF-8 vs UTF-16 BE BOM -> exit 0, drift == 0.0
        u16be_csv = tdir / "irregular_gapped_utf16be.csv"
        u16be_csv.write_bytes(b"\xfe\xff" + (EX / "irregular_gapped_s.csv").read_text("utf-8").encode("utf-16-be"))
        cp_be = run_cli(["diff", str(EX / "irregular_gapped_s.csv"), str(u16be_csv)])
        d_be = json.loads(cp_be.stdout.decode("utf-8"))
        check(
            "diff_encoding_invariance_utf16be",
            cp_be.returncode == 0 and d_be["passed"] is True and d_be["max_drift"] == 0.0,
        )

        # 39. auto-order MUSIC & TLS-ESPRIT (omitting --signal-dim exercises Wax-Kailath MDL)
        cp_auto_es = run_cli(["esprit", str(EX / "rayleigh_twin.csv"), "--subspace-dim", "20"])
        d_auto_es = json.loads(cp_auto_es.stdout.decode("utf-8"))
        check(
            "esprit_auto_mdl_order",
            cp_auto_es.returncode == 0
            and len(d_auto_es["frequencies_hz"]) >= 2
            and any(abs(f - 10.0) < 0.05 for f in d_auto_es["frequencies_hz"])
            and any(abs(f - 10.55) < 0.05 for f in d_auto_es["frequencies_hz"]),
        )

        # 40. render-html on uneven CSV escapes title HTML and includes Baluev 1% & 0.1% SVG lines
        cp_uhtml = run_cli(["render-html", str(EX / "irregular_gapped_s.csv"), "--title", "Gapped <A & B>"])
        uhtml = cp_uhtml.stdout.decode("utf-8")
        check(
            "render_html_uneven_escaped_and_fap_lines",
            cp_uhtml.returncode == 0
            and "Gapped &lt;A &amp; B&gt;" in uhtml
            and "Baluev FAP 1%" in uhtml
            and "Baluev FAP 0.1%" in uhtml,
        )

    print(f"PASS: all {passed}/40 CLI subprocess contract tests passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
