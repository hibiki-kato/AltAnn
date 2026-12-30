"""Verify checkout selection even on a developer machine with stale build files."""
from argparse import Namespace
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from altann import runtime


class RuntimeTests(unittest.TestCase):
    def test_supported_hosts(self):
        for system, cpu, expected in [('Linux', 'x86_64', 'linux-amd64'),
                                      ('Linux', 'aarch64', 'linux-arm64'),
                                      ('Darwin', 'x86_64', 'macos-amd64'),
                                      ('Darwin', 'arm64', 'macos-arm64')]:
            with self.subTest(system=system, cpu=cpu), patch('platform.system', return_value=system), \
                    patch('platform.machine', return_value=cpu):
                self.assertEqual('-'.join(runtime.host_platform()), expected)

    def test_priority(self):
        with TemporaryDirectory() as tmp, patch.object(runtime, 'ROOT', Path(tmp)):
            bundled = runtime.ROOT / 'prebuilt' / '-'.join(runtime.host_platform()) / 'bin' / 'altann-core'
            built = runtime.ROOT / 'build' / 'altann-core'
            for path in (built, bundled):
                path.parent.mkdir(parents=True)
                path.touch(mode=0o755)
                self.assertEqual(runtime.find_core(Namespace(core=None)), path.resolve())
            self.assertEqual(runtime.find_core(Namespace(core=built)), built.resolve())
            with self.assertRaises(ValueError):
                runtime.find_core(Namespace(core=runtime.ROOT / 'missing'))
