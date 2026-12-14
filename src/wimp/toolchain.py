"""Resolve installed CLI tools without searching the working directory."""
import os
import shutil


def executable(name):
    directories = (p for p in os.get_exec_path() if os.path.isabs(p))
    path = shutil.which(name, path=os.pathsep.join(directories))
    if not path:
        raise FileNotFoundError(f"Required release tool is unavailable: {name}")
    return path
