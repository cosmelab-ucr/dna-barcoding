"""The Codespace uses the 2025 image as it is; students read the container, never build it.

python3 -m unittest discover -s tests -v
"""

import hashlib
import json
import re
import unittest
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
IMAGE = "ghcr.io/cosmelab/dna-barcoding-analysis:latest"
# sha256 of the 2025 container/Dockerfile (dna-barcoding-analysis), line endings LF
DOCKERFILE_2025 = "927f6c549a195a068806108d3957f572c40156b2883a7e3f33658fce197fc391"
DOCKER_WORDS = re.compile(
    r"docker run|docker build|docker pull|docker-compose|docker-in-docker"
)


def repo_files():
    for p in ROOT.rglob("*"):
        parts = p.relative_to(ROOT).parts
        if (
            p.is_file()
            and parts[0] not in (".git", "results", "tests")
            and "__pycache__" not in parts
        ):
            yield p


class TestContainer(unittest.TestCase):
    def test_devcontainer_uses_image(self):
        config = json.loads((ROOT / ".devcontainer" / "devcontainer.json").read_text())
        self.assertEqual(config["image"], IMAGE)
        self.assertNotIn("build", config)

    def test_dockerfile_is_2025(self):
        data = (ROOT / "container" / "Dockerfile").read_bytes()
        self.assertEqual(hashlib.sha256(data).hexdigest(), DOCKERFILE_2025)

    def test_no_image_workflow(self):
        workflows = ROOT / ".github" / "workflows"
        found = []
        if workflows.is_dir():
            for f in workflows.iterdir():
                if re.search(r"docker|ghcr|build-push", f.read_text(), re.I):
                    found.append(f.name)
        self.assertEqual(found, [])

    def test_no_docker_commands_outside_container(self):
        found = []
        for p in repo_files():
            if p.relative_to(ROOT).parts[0] == "container":
                continue
            try:
                text = p.read_text()
            except UnicodeDecodeError:
                continue
            if DOCKER_WORDS.search(text):
                found.append(str(p.relative_to(ROOT)))
        self.assertEqual(found, [])


if __name__ == "__main__":
    unittest.main()
