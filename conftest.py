"""Present so that pytest puts the repository root on sys.path.

Without this file the tests cannot `import src`, because pytest would only
add the tests/ directory itself.
"""