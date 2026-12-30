#!/usr/bin/env node
"use strict";

const fs = require("node:fs");
const path = require("node:path");
const crypto = require("node:crypto");

const MAX_INPUT_BYTES = 16 * 1024 * 1024;
const VERSION = "0.1.1";

function loadMoonLib() {
  const repoRoot = path.resolve(__dirname, "..");
  const candidates = [
    path.join(repoRoot, "_build", "js", "release", "build", "js", "js.js"),
    path.join(repoRoot, "_build", "js", "debug", "build", "js", "js.js"),
    path.join(repoRoot, "target", "js", "release", "build", "js", "js.js"),
    path.join(repoRoot, "target", "js", "debug", "build", "js", "js.js"),
  ];
  for (const p of candidates) {
    if (fs.existsSync(p)) {
      return require(p);
    }
  }
  throw new Error(
    "Compiled MoonBit JS bundle not found. Run `moon build --target js --release --deny-warn` first."
  );
}

function fail(code, message, extraData) {
  const payload = extraData
    ? { ok: false, code, error: message, data: extraData }
    : { ok: false, code, error: message };
  process.stderr.write(JSON.stringify(payload) + "\n");
  process.exit(code);
}

function printHelp() {
  const text = [
    "moonbit-spectrum CLI (MieMie1231/spectrum v" + VERSION + ")",
    "",
    "Usage:",
    "  node tools/spectrum.cjs <command> [input.csv | --stdin] [options]",
    "",
    "Subcommands:",
    "  lomb          Standard / Floating-Mean Lomb-Scargle periodogram + Baluev FAP",
    "  dpss          Generate exact DPSS Slepian tapers (--n N --nw NW [--k K])",
    "  multitaper    Thomson Multitaper PSD (--nw --k --nfft --weighting --ftest)",
    "  burg          Burg Maximum-Entropy AR spectral estimator",
    "  yule-walker   Yule-Walker Levinson-Durbin AR spectral estimator",
    "  modcov        Modified Covariance (Marple) AR spectral estimator",
    "  music         MUSIC super-resolution pseudospectrum",
    "  esprit        TLS-ESPRIT gridless continuous frequency estimator",
    "  prony         Prony damped-exponential decomposition (frequency + damping)",
    "  audit         Independent fail-closed mathematical audit certificate (exit 0/3)",
    "  diff          Physical-unit & encoding invariance diff (<fileA> <fileB>, exit 0/3)",
    "  render-svg    Render offline multi-panel SVG visualization",
    "  render-html   Render self-contained offline HTML5 dashboard",
    "",
    "Common Options:",
    "  --stdin              Read raw CSV bytes from stdin (16 MiB cap)",
    "  --out <path>         Write output atomically to <path>",
    "  --exclusive          With --out, fail with exit code 2 if target already exists",
    "  --help, -h           Show this help message",
    "  --version, -v        Show CLI version",
    "",
    "Exit Codes:",
    "  0  Success / certified / diff passed",
    "  2  CLI usage, I/O, encoding, size-cap (>16 MiB), parse, or collision error",
    "  3  Audit certification failed or diff tolerance exceeded",
  ].join("\n");
  process.stdout.write(text + "\n");
}

function parseNumberFlag(name, raw, isInt, requirePositive) {
  if (raw === undefined || raw === null || raw === "") {
    fail(2, `missing value for flag ${name}`);
  }
  const n = Number(raw);
  if (!Number.isFinite(n)) {
    fail(2, `invalid numeric value for ${name}: ${raw}`);
  }
  if (isInt && !Number.isInteger(n)) {
    fail(2, `flag ${name} requires an integer, got: ${raw}`);
  }
  if (requirePositive && n <= 0) {
    fail(2, `flag ${name} must be strictly positive, got: ${raw}`);
  }
  return n;
}

function parseArgs(argv) {
  const args = argv.slice(2);
  if (args.length === 0 || args[0] === "--help" || args[0] === "-h") {
    printHelp();
    process.exit(0);
  }
  if (args[0] === "--version" || args[0] === "-v") {
    process.stdout.write(`MieMie1231/spectrum ${VERSION}\n`);
    process.exit(0);
  }
  const cmd = args[0];
  const positionals = [];
  const flags = Object.create(null);
  const valueFlags = new Set([
    "--out",
    "--norm",
    "--samples-per-peak",
    "--nyquist-factor",
    "--fmin",
    "--fmax",
    "--n",
    "--nw",
    "--k",
    "--nfft",
    "--weighting",
    "--order",
    "--auto-order",
    "--max-order",
    "--signal-dim",
    "--subspace-dim",
    "--mode",
    "--tol",
    "--title",
  ]);
  const boolFlags = new Set([
    "--stdin",
    "--exclusive",
    "--fixed-mean",
    "--ftest",
    "--help",
    "-h",
  ]);

  for (let i = 1; i < args.length; i += 1) {
    const tok = args[i];
    if (tok === "--help" || tok === "-h") {
      printHelp();
      process.exit(0);
    }
    if (boolFlags.has(tok)) {
      flags[tok] = true;
    } else if (valueFlags.has(tok)) {
      if (i + 1 >= args.length) {
        fail(2, `missing argument after ${tok}`);
      }
      flags[tok] = args[i + 1];
      i += 1;
    } else if (tok.startsWith("-")) {
      fail(2, `unrecognized option: ${tok}`);
    } else {
      positionals.push(tok);
    }
  }
  if (flags["--exclusive"] && !flags["--out"]) {
    fail(2, "--exclusive requires --out <path>");
  }
  return { cmd, positionals, flags };
}

function readFileBytesStrict(filePath) {
  let stat;
  try {
    stat = fs.statSync(filePath);
  } catch (err) {
    fail(2, `cannot access input file '${filePath}': ${err.message}`);
  }
  if (!stat.isFile()) {
    fail(2, `input path is not a regular file: '${filePath}'`);
  }
  if (stat.size > MAX_INPUT_BYTES) {
    fail(
      2,
      `input file '${filePath}' size ${stat.size} bytes exceeds maximum allowed ${MAX_INPUT_BYTES} bytes`
    );
  }
  let buf;
  try {
    buf = fs.readFileSync(filePath);
  } catch (err) {
    fail(2, `failed to read '${filePath}': ${err.message}`);
  }
  if (buf.length > MAX_INPUT_BYTES) {
    fail(
      2,
      `input buffer size ${buf.length} bytes exceeds maximum allowed ${MAX_INPUT_BYTES} bytes`
    );
  }
  return new Uint8Array(buf.buffer, buf.byteOffset, buf.byteLength);
}

function readStdinBytesStrict() {
  const chunks = [];
  let total = 0;
  const buf = Buffer.allocUnsafe(65536);
  let fd;
  try {
    fd = 0;
    while (true) {
      let bytesRead = 0;
      try {
        bytesRead = fs.readSync(fd, buf, 0, buf.length, null);
      } catch (err) {
        if (err && err.code === "EAGAIN") {
          continue;
        }
        if (err && err.code === "EOF") {
          break;
        }
        throw err;
      }
      if (bytesRead <= 0) {
        break;
      }
      total += bytesRead;
      if (total > MAX_INPUT_BYTES) {
        fail(
          2,
          `stdin payload exceeds maximum allowed ${MAX_INPUT_BYTES} bytes`
        );
      }
      chunks.push(Buffer.from(buf.subarray(0, bytesRead)));
    }
  } catch (err) {
    fail(2, `failed reading stdin: ${err.message}`);
  }
  const full = Buffer.concat(chunks, total);
  return new Uint8Array(full.buffer, full.byteOffset, full.byteLength);
}

function loadSingleInputBytes(positionals, flags) {
  if (flags["--stdin"] && positionals.length > 0) {
    fail(2, "cannot specify both --stdin and an input file path");
  }
  if (flags["--stdin"]) {
    return readStdinBytesStrict();
  }
  if (positionals.length !== 1) {
    fail(2, "expected exactly 1 input file path (or --stdin)");
  }
  return readFileBytesStrict(positionals[0]);
}

function writeOutputAtomic(content, outPath, exclusive) {
  if (!outPath) {
    process.stdout.write(content);
    if (!content.endsWith("\n")) {
      process.stdout.write("\n");
    }
    return;
  }
  const resolved = path.resolve(outPath);
  const dir = path.dirname(resolved);
  if (!fs.existsSync(dir)) {
    fail(2, `output parent directory does not exist: '${dir}'`);
  }
  if (exclusive) {
    let fd;
    try {
      fd = fs.openSync(resolved, "wx");
    } catch (err) {
      fail(
        2,
        `exclusive output write refused for '${outPath}': ${err.message}`
      );
    }
    try {
      fs.writeFileSync(fd, content, "utf8");
      fs.fsyncSync(fd);
    } catch (err) {
      try {
        fs.closeSync(fd);
      } catch (_) {}
      try {
        fs.unlinkSync(resolved);
      } catch (_) {}
      fail(2, `failed writing '${outPath}': ${err.message}`);
    }
    fs.closeSync(fd);
    return;
  }
  const rand = crypto.randomBytes(6).toString("hex");
  const tmpPath = path.join(dir, `.${path.basename(resolved)}.tmp.${process.pid}.${rand}`);
  try {
    const fd = fs.openSync(tmpPath, "wx");
    try {
      fs.writeFileSync(fd, content, "utf8");
      fs.fsyncSync(fd);
    } finally {
      fs.closeSync(fd);
    }
    fs.renameSync(tmpPath, resolved);
  } catch (err) {
    try {
      if (fs.existsSync(tmpPath)) {
        fs.unlinkSync(tmpPath);
      }
    } catch (_) {}
    fail(2, `atomic write failed for '${outPath}': ${err.message}`);
  }
}

function handleMoonResponse(rawJson, flags, expectText) {
  let resp;
  try {
    resp = JSON.parse(rawJson);
  } catch (err) {
    fail(2, `internal JSON bridge parse error: ${err.message}`);
  }
  if (!resp.ok) {
    const code = typeof resp.code === "number" ? resp.code : 2;
    if (resp.data !== undefined && flags["--out"]) {
      writeOutputAtomic(
        JSON.stringify(resp.data, null, 2) + "\n",
        flags["--out"],
        Boolean(flags["--exclusive"])
      );
    }
    fail(code, resp.error || "spectral operation failed", resp.data);
  }
  if (expectText) {
    writeOutputAtomic(
      String(resp.text || ""),
      flags["--out"],
      Boolean(flags["--exclusive"])
    );
  } else {
    writeOutputAtomic(
      JSON.stringify(resp.data) + "\n",
      flags["--out"],
      Boolean(flags["--exclusive"])
    );
  }
}

function main() {
  const { cmd, positionals, flags } = parseArgs(process.argv);
  let lib;
  try {
    lib = loadMoonLib();
  } catch (err) {
    fail(2, err.message);
  }

  switch (cmd) {
    case "lomb": {
      const raw = loadSingleInputBytes(positionals, flags);
      const norm = flags["--norm"] || "standard";
      const floatingMean = !flags["--fixed-mean"];
      const spp =
        flags["--samples-per-peak"] !== undefined
          ? parseNumberFlag("--samples-per-peak", flags["--samples-per-peak"], false, true)
          : 5.0;
      const nyq =
        flags["--nyquist-factor"] !== undefined
          ? parseNumberFlag("--nyquist-factor", flags["--nyquist-factor"], false, true)
          : 5.0;
      const fmin =
        flags["--fmin"] !== undefined
          ? parseNumberFlag("--fmin", flags["--fmin"], false, true)
          : -1.0;
      const fmax =
        flags["--fmax"] !== undefined
          ? parseNumberFlag("--fmax", flags["--fmax"], false, true)
          : -1.0;
      const out = lib.cli_lomb_bytes(raw, norm, floatingMean, spp, nyq, fmin, fmax);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "dpss": {
      if (positionals.length > 0 || flags["--stdin"]) {
        fail(2, "dpss takes --n, --nw, and optional --k (no CSV input)");
      }
      const n = parseNumberFlag("--n", flags["--n"], true, true);
      const nw = parseNumberFlag("--nw", flags["--nw"], false, true);
      const k =
        flags["--k"] !== undefined
          ? parseNumberFlag("--k", flags["--k"], true, true)
          : -1;
      const out = lib.cli_dpss(n, nw, k);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "multitaper": {
      const raw = loadSingleInputBytes(positionals, flags);
      const nw =
        flags["--nw"] !== undefined
          ? parseNumberFlag("--nw", flags["--nw"], false, true)
          : 3.5;
      const k =
        flags["--k"] !== undefined
          ? parseNumberFlag("--k", flags["--k"], true, true)
          : -1;
      const nfft =
        flags["--nfft"] !== undefined
          ? parseNumberFlag("--nfft", flags["--nfft"], true, true)
          : -1;
      const weighting = flags["--weighting"] || "adaptive";
      const ftest = Boolean(flags["--ftest"]);
      const out = lib.cli_multitaper_bytes(raw, nw, k, nfft, weighting, ftest);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "burg":
    case "yule-walker":
    case "modcov": {
      const raw = loadSingleInputBytes(positionals, flags);
      const order =
        flags["--order"] !== undefined
          ? parseNumberFlag("--order", flags["--order"], true, true)
          : 4;
      const autoCrit = flags["--auto-order"] || "";
      const maxOrder =
        flags["--max-order"] !== undefined
          ? parseNumberFlag("--max-order", flags["--max-order"], true, true)
          : 12;
      const nfft =
        flags["--nfft"] !== undefined
          ? parseNumberFlag("--nfft", flags["--nfft"], true, true)
          : 512;
      const out = lib.cli_ar_bytes(raw, cmd, order, autoCrit, maxOrder, nfft);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "music": {
      const raw = loadSingleInputBytes(positionals, flags);
      const sigDim =
        flags["--signal-dim"] !== undefined
          ? parseNumberFlag("--signal-dim", flags["--signal-dim"], true, true)
          : -1;
      const subDim =
        flags["--subspace-dim"] !== undefined
          ? parseNumberFlag("--subspace-dim", flags["--subspace-dim"], true, true)
          : -1;
      const nfft =
        flags["--nfft"] !== undefined
          ? parseNumberFlag("--nfft", flags["--nfft"], true, true)
          : 2048;
      const out = lib.cli_music_bytes(raw, sigDim, subDim, nfft);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "esprit": {
      const raw = loadSingleInputBytes(positionals, flags);
      const sigDim =
        flags["--signal-dim"] !== undefined
          ? parseNumberFlag("--signal-dim", flags["--signal-dim"], true, true)
          : -1;
      const subDim =
        flags["--subspace-dim"] !== undefined
          ? parseNumberFlag("--subspace-dim", flags["--subspace-dim"], true, true)
          : -1;
      const out = lib.cli_esprit_bytes(raw, sigDim, subDim);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "prony": {
      const raw = loadSingleInputBytes(positionals, flags);
      const order =
        flags["--order"] !== undefined
          ? parseNumberFlag("--order", flags["--order"], true, true)
          : 4;
      const out = lib.cli_prony_bytes(raw, order);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "audit": {
      const raw = loadSingleInputBytes(positionals, flags);
      const mode = flags["--mode"] || "auto";
      const order =
        flags["--order"] !== undefined
          ? parseNumberFlag("--order", flags["--order"], true, true)
          : 4;
      const nw =
        flags["--nw"] !== undefined
          ? parseNumberFlag("--nw", flags["--nw"], false, true)
          : 3.5;
      const k =
        flags["--k"] !== undefined
          ? parseNumberFlag("--k", flags["--k"], true, true)
          : -1;
      const sigDim =
        flags["--signal-dim"] !== undefined
          ? parseNumberFlag("--signal-dim", flags["--signal-dim"], true, true)
          : 4;
      const out = lib.cli_audit_bytes(raw, mode, order, nw, k, sigDim);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "diff": {
      if (flags["--stdin"] || positionals.length !== 2) {
        fail(2, "diff requires exactly two file paths: diff <fileA> <fileB> [--tol <float>]");
      }
      const rawA = readFileBytesStrict(positionals[0]);
      const rawB = readFileBytesStrict(positionals[1]);
      const tol =
        flags["--tol"] !== undefined
          ? parseNumberFlag("--tol", flags["--tol"], false, false)
          : 1.0e-9;
      const out = lib.cli_diff_bytes(rawA, rawB, tol);
      handleMoonResponse(out, flags, false);
      break;
    }
    case "render-svg": {
      const raw = loadSingleInputBytes(positionals, flags);
      const title = flags["--title"] || "";
      const out = lib.cli_render_svg_bytes(raw, title);
      handleMoonResponse(out, flags, true);
      break;
    }
    case "render-html": {
      const raw = loadSingleInputBytes(positionals, flags);
      const title = flags["--title"] || "";
      const out = lib.cli_render_html_bytes(raw, title);
      handleMoonResponse(out, flags, true);
      break;
    }
    default:
      fail(2, `unknown command '${cmd}'. Run with --help to list supported commands.`);
  }
}

main();
