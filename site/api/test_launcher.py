"""Launcher selection and CLI adapter contracts; no provider calls."""
import importlib.util
import os
from pathlib import Path
import pty
import select
import subprocess
import tempfile
import unittest

STATIC = Path(__file__).resolve().parents[1] / 'dist/challenge'


class LauncherTests(unittest.TestCase):
    def test_terminal_checklist_selects_multiple_clis(self):
        source = (STATIC / 'go').read_text().rsplit('main "$@"', 1)[0]
        with tempfile.TemporaryDirectory() as work:
            script = Path(work) / 'go'
            script.write_text(source + '\nget_key() { KEY=test; }\nfind_docker() { return 1; }\n'
                              'run_native() { printf "RUN:%s\\n" "$AGENT"; }\nmain "$@"\n')
            pid, master = pty.fork()
            if pid == 0:
                os.environ['HOME'] = work
                os.execvp('sh', ['sh', str(script)])
            output = b''
            try:
                while b'Enter' not in output:
                    self.assertTrue(select.select([master], [], [], 5)[0], output)
                    chunk = os.read(master, 8192)
                    self.assertTrue(chunk, output)
                    output += chunk
                os.write(master, b'123\n')
                while select.select([master], [], [], 5)[0]:
                    try:
                        chunk = os.read(master, 8192)
                    except OSError:
                        break
                    if not chunk:
                        break
                    output += chunk
                _, status = os.waitpid(pid, 0)
                self.assertEqual(os.waitstatus_to_exitcode(status), 0, output)
                for cli in ['codex', 'agy', 'opencode']:
                    self.assertIn(('RUN:' + cli).encode(), output)
                self.assertNotIn(b'RUN:claude', output)
                self.assertIn(b'[x]', output)
            finally:
                os.close(master)

    def launch(self, args):
        source = (STATIC / 'go').read_text().rsplit('main "$@"', 1)[0]
        with tempfile.TemporaryDirectory() as work:
            script = source + '''
get_key() { KEY=test; }
find_docker() { return 1; }
run_native() { printf '%s\\n' "$AGENT"; }
main "$@"
'''
            return subprocess.run(['sh', '-s', '--', *args], input=script, text=True,
                                  cwd=work, capture_output=True, env={'HOME': work, 'PATH': '/usr/bin:/bin'})

    def test_runs_every_selected_cli_once(self):
        result = self.launch(['--agents', 'codex,agy,opencode,codex'])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertCountEqual(result.stdout.splitlines(), ['codex', 'agy', 'opencode'])

    def test_single_agent_stays_supported(self):
        result = self.launch(['--agent', 'claude'])
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(result.stdout.strip(), 'claude')

    def test_rejects_unknown_selection_before_launching(self):
        result = self.launch(['--agents', 'codex,unknown'])
        self.assertNotEqual(result.returncode, 0)
        self.assertEqual(result.stdout, '')

    def test_missing_selection_value_has_useful_error(self):
        result = self.launch(['--agents'])
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('requires', result.stderr)

    def test_opencode_uses_noninteractive_run_with_prompt_and_optional_model(self):
        spec = importlib.util.spec_from_file_location('worker', STATIC / 'worker.py')
        worker = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(worker)
        name, _, build = worker.PRESETS['opencode']
        self.assertEqual(name, 'OpenCode')
        command = build(None)
        self.assertEqual(command[:2], ['opencode', 'run'])
        self.assertIn('{prompt}', command)
        self.assertIn('--auto', command)
        self.assertNotIn('--model', command)
        self.assertEqual(build('provider/model')[-2:], ['--model', 'provider/model'])


if __name__ == '__main__':
    unittest.main()
