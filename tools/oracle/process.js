import { spawn } from 'node:child_process';

// Separate systemd scopes cap worker processes and their descendants, including Node
// subprocesses launched by tests. The caller can use the same wrapper for the CLI itself.
export function runNode(args, options = {}) {
  return new Promise((resolve, reject) => {
    const child = spawn('systemd-run', [
      '--user', '--scope', '-q', '-p', 'MemoryMax=4G', '-p', 'MemorySwapMax=0',
      'chrt', '-i', '0', 'ionice', '-c3', process.execPath, ...args,
    ], options);
    child.once('error', reject);
    child.once('close', (status, signal) => resolve({ status, signal }));
  });
}
