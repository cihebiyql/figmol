#!/usr/bin/env node
/**
 * FigMOL cross-platform npm CLI launcher.
 * Bridges seamlessly to local `figmol` Python CLI or `uvx --from figmol figmol` with zero manual setup.
 */

const { spawn, spawnSync } = require('child_process');
const path = require('path');
const fs = require('fs');
const os = require('os');

const isWin = process.platform === 'win32';
const exeName = isWin ? 'figmol.exe' : 'figmol';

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
  const homes = [
    path.join(os.homedir(), '.figmol', 'venv', isWin ? 'Scripts' : 'bin', exeName),
  ];
  for (const h of homes) {
    if (fs.existsSync(h)) return h;
  }
  return null;
}

function launch(cmd, args) {
  const child = spawn(cmd, args, { stdio: 'inherit' });
  child.on('exit', (code, signal) => {
    if (signal) process.kill(process.pid, signal);
    process.exit(code ?? 0);
  });
  child.on('error', (err) => {
    console.error(`[figmol] Failed to launch ${cmd}: ${err.message}`);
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
    launch(uvx, ['--from', 'figmol', 'figmol', ...args]);
  } else {
    const py = findCommand(isWin ? 'python.exe' : 'python3') || findCommand('python');
    if (py) {
      const check = spawnSync(py, ['-c', 'import figmol'], { stdio: 'ignore' });
      if (check.status === 0) {
        launch(py, ['-m', 'figmol.cli', ...args]);
        return;
      }
    }
    console.error(
      '\nFigMOL Python engine is not installed yet.\n' +
        'Install it in one command:\n\n' +
        '  pip install figmol\n\n' +
        'Or install uv (https://docs.astral.sh/uv/) so `npx figmol` auto-runs via uvx.\n',
    );
    process.exit(1);
  }
}
