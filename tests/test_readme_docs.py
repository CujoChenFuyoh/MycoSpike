"""README language, installation examples, links and package-resource checks."""
from pathlib import Path
import re
import unittest

ROOT = Path(__file__).resolve().parents[1]


def bash_commands(text):
    blocks = re.findall(r"```bash\n(.*?)```", text, re.S)
    return [[line.strip() for line in block.splitlines()
             if line.strip() and not line.lstrip().startswith("#")] for block in blocks]


class ReadmeTests(unittest.TestCase):
    def test_homepage_is_english_with_separate_chinese_readme(self):
        english = (ROOT / "README.md").read_text(encoding="utf-8")
        chinese = (ROOT / "README.zh-CN.md").read_text(encoding="utf-8")
        self.assertFalse(any("\u3400" <= c <= "\u9fff" for c in english))
        self.assertIn("[Chinese](README.zh-CN.md)", english)
        self.assertIn("[English](README.md)", chinese)
        self.assertIn("统一分析入口", chinese)

    def test_installation_includes_clone_permissions_and_version(self):
        expected = ["conda activate fungamr_meta",
                    "git clone https://github.com/CujoChenFuyoh/rrmg-fungal-spikein.git",
                    "cd rrmg-fungal-spikein",
                    "chmod +x rrmg_submit.sh rrmg_run_local.sh",
                    "python -m pip install .", "rrmg --version"]
        for name in ("README.md", "README.zh-CN.md"):
            self.assertEqual(bash_commands((ROOT/name).read_text(encoding="utf-8"))[0], expected)

    def test_both_languages_keep_identical_commands_and_valid_links(self):
        english = (ROOT/"README.md").read_text(encoding="utf-8")
        chinese = (ROOT/"README.zh-CN.md").read_text(encoding="utf-8")
        self.assertEqual(bash_commands(english), bash_commands(chinese))
        for text in (english, chinese):
            for target in re.findall(r"\[[^\]]+\]\(([^)]+)\)", text):
                if not target.startswith(("http:", "https:", "#")):
                    self.assertTrue((ROOT/target.split("#")[0]).is_file(), target)

    def test_chinese_readme_is_in_core_and_source_package(self):
        self.assertIn("README.zh-CN.md", (ROOT/"src/rrmg_cli/core_files.txt").read_text().splitlines())
        self.assertIn("include README.zh-CN.md", (ROOT/"MANIFEST.in").read_text().splitlines())


if __name__ == "__main__":
    unittest.main()
