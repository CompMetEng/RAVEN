"""Tests of changelog.py: python -m unittest discover .github/scripts"""
import unittest

from changelog import merge_back, release, split

BEFORE = """# Changelog

## Unreleased

### Breaking changes

* A

### Changes

* B

#### Files

* F

## 1.0.0 (2026-01-01)

* Old
"""


class TestChangelog(unittest.TestCase):
    def test_release_names_the_section(self):
        self.assertEqual(release(BEFORE, "1.1.0", "2026-02-02"), BEFORE.replace("## Unreleased", "## 1.1.0 (2026-02-02)"))

    def test_release_refuses_an_empty_section_and_a_known_version(self):
        for text, version in (("# Changelog\n\n## Unreleased\n\n", "1.1.0"), (BEFORE, "1.0.0"), ("# Changelog\n", "1.1.0")):
            with self.assertRaises(SystemExit):
                release(text, version, "2026-02-02")

    def test_merge_back_gives_an_empty_unreleased_section(self):
        released = release(BEFORE, "1.1.0", "2026-02-02")
        self.assertEqual(merge_back(BEFORE, released), released.replace("## 1.1.0", "## Unreleased\n\n## 1.1.0"))

    def test_merge_back_keeps_later_entries_unreleased(self):
        released = release(BEFORE, "1.1.0", "2026-02-02")
        develop = BEFORE.replace("* A\n", "* A\n* C\n").replace("* F\n", "* F\n* G\n* H\n").replace("* Old", "* Old, corrected")
        merged = merge_back(develop, released)
        parts = {name: body for name, _, body in split(merged)[1]}
        self.assertEqual(parts["Unreleased"], "\n### Breaking changes\n\n* C\n\n### Changes\n\n#### Files\n\n* G\n* H\n\n")
        self.assertNotIn("* C", parts["1.1.0"])
        self.assertEqual(parts["1.0.0"], "\n* Old, corrected\n")
        self.assertEqual(merge_back(merged, released), merged)


if __name__ == "__main__":
    unittest.main()
