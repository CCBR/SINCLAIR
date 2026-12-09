import shutil

import setuptools
from setuptools.command.build_py import build_py


class BuildPy(build_py):
    """Preserve executable permissions of bundled Python scripts."""

    def build_module(self, module, module_file, package):
        output, copied = super().build_module(module, module_file, package)
        if not self.dry_run:
            shutil.copymode(module_file, output)
        return output, copied


if __name__ == "__main__":
    setuptools.setup(cmdclass={"build_py": BuildPy})
