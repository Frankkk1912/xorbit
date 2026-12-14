#!/usr/bin/env node
import { spawnSync } from 'node:child_process';
import { mkdirSync } from 'node:fs';
import { dirname, resolve } from 'node:path';
import { fileURLToPath } from 'node:url';

const root = resolve(dirname(fileURLToPath(import.meta.url)), '..');
const cacheRoot = resolve(process.env.XORBIT_TEST_CACHE_DIR || root, '.test-cache');
mkdirSync(cacheRoot, { recursive: true });
const env = {
  ...process.env,
  UV_CACHE_DIR: process.env.UV_CACHE_DIR || resolve(cacheRoot, 'uv'),
  PYTHONPYCACHEPREFIX: process.env.PYTHONPYCACHEPREFIX || resolve(cacheRoot, 'pycache'),
};
const deferredPythonSuites = ['docking-visualization'];
const includeDeferred = process.argv.includes('--include-deferred');
const pythonSuites = [
  'molecular-modeling-environment',
  'docking-to-md-handoff',
  'docking-simulation-run',
  'docking-complex-analysis',
  ...(includeDeferred ? deferredPythonSuites : []),
  'ligand-parameterization',
  'md-simulation-run',
  'md-simulation-plotting',
];
if (!includeDeferred) {
  process.stderr.write(
    `Skipping deferred Python suites: ${deferredPythonSuites.join(', ')}. Run npm run test:all to include them.\n`,
  );
}
const commands = [
  [process.execPath, ['--test', 'tests/*.test.mjs']],
  ...pythonSuites.map((skill) => ['uv', ['run', '--locked', 'python', '-m', 'unittest', 'discover', '-s', `skills/${skill}/tests`]]),
];
// The MCP server is a separate uv project with its own lock.
commands.push(['uv', ['run', '--locked', '--project', 'mcp-server', 'python', '-m', 'unittest', 'discover', '-s', 'mcp-server/tests']]);
for (const [command, args] of commands) {
  const result = spawnSync(command, args, { cwd: root, env, stdio: 'inherit', shell: false });
  if (result.error) throw result.error;
  if (result.status !== 0) process.exit(result.status ?? 1);
}
