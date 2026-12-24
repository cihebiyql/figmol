#!/usr/bin/env node
/**
 * FigMOL MCP stdio server launcher for `npx -y figmol-mcp` in Claude Desktop, Cursor, WorkBuddy & Codex.
 * Keeps stdout 100% pure JSON-RPC stdio (never prints banner noise to stdout!).
 */

const { spawn, spawnSync } = require('child_process');
const path = require('path');
const fs = require('fs');
const os = require('os');

const isWin = process.platform === 'win32';
const exeName = isWin ? 'figmol-mcp.exe' : 'figmol-mcp';

function findCommand(cmd) {
  const probe = spawnSync(isWin ? 'where' : 'which', [cmd], { encoding: 'utf8', stdio: ['ignore', 'pipe', 'ignore'] });
  if (probe.status !== 0 || !probe.stdout) return null;
  const selfDir = path.resolve(__dirname);
  const candidates = probe.stdout
    .split(/\r?\n/)
    .map((s) => s.trim())
    .filter(Boolean)
    .filter((p) => !path.resolve(p).startsWith(selfDir) && !p.toLowerCase().endsWith('.cmd') && !p.toLowerCase().endsWith('.ps1'));
  return candidates[0] || null;
}

function findLocalVenvExe() {
  const candidate = path.join(os.homedir(), '.figmol', 'venv', isWin ? 'Scripts' : 'bin', exeName);
  return fs.existsSync(candidate) ? candidate : null;
}

function launch(cmd, args) {
  const child = spawn(cmd, args, { stdio: 'inherit' });
  child.on('exit', (code, signal) => {
    if (signal) process.kill(process.pid, signal);
    process.exit(code ?? 0);
  });
  child.on('error', (err) => {
    console.error(`[figmol-mcp] Failed to launch ${cmd}: ${err.message}`);
    process.exit(1);
  });
}

const args = process.argv.slice(2);
const direct = findLocalVenvExe() || findCommand(exeName);
if (direct) {
  launch(direct, args);
} else {
  const uvx = findCommand(isWin ? 'uvx.exe' : 'uvx');
  if (uvx) {
    launch(uvx, ['--from', 'figmol', 'figmol-mcp', ...args]);
  } else {
    const py = findCommand(isWin ? 'python.exe' : 'python3') || findCommand('python');
    if (py) {
      const check = spawnSync(py, ['-c', 'import figmol'], { stdio: 'ignore' });
      if (check.status === 0) {
        launch(py, ['-m', 'figmol.mcp_server', ...args]);
        return;
      }
    }
    console.error('[figmol-mcp] Install the FigMOL Python package first (`pip install figmol`) or install `uv` for zero-setup `npx -y figmol-mcp`.');
    process.exit(1);
  }
}
