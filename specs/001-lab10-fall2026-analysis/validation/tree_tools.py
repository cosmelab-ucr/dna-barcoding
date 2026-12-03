#!/usr/bin/env python3
"""What the course image offers for the tree step (validation only).

    hpc/run-in-container.sh python3 specs/001-lab10-fall2026-analysis/validation/tree_tools.py
"""
import importlib
import shutil
import subprocess

for exe in ("iqtree", "iqtree2", "iqtree3"):
    path = shutil.which(exe)
    print(exe, path)
    if path:
        print("  ", subprocess.run([exe, "--version"], capture_output=True, text=True).stdout.splitlines()[:1])
for mod in ("toytree", "toyplot", "toyplot.png", "toyplot.pdf", "toyplot.svg", "matplotlib"):
    try:
        m = importlib.import_module(mod)
        print(mod, getattr(m, "__version__", "ok"))
    except Exception as e:
        print(mod, "FAILED", e)
import toytree
t = toytree.tree("((a:1,b:1)90:1,(c:1,d:1)75:1,e:1);")
print("support by idx:", [(n.idx, n.support) for n in t.traverse() if not n.is_leaf()])
print("names by idx:", [(n.idx, n.name) for n in t.traverse()])
