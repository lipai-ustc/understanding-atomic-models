"""verify.py - Check all Python files for corruption."""
import ast, os, sys
ws = sys.argv[1] if len(sys.argv) > 1 else "."
bad = 0
for root, dirs, files in os.walk(ws):
    dirs[:] = [d for d in dirs if d not in ('__pycache__', '.git')]
    for fn in files:
        if fn.endswith('.py'):
            fpath = os.path.join(root, fn)
            with open(fpath, 'rb') as f:
                raw = f.read()
            try:
                ast.parse(raw.decode())
                if raw.count(b'\x00'):
                    print(f"NULLS: {fpath}")
                    bad += 1
            except SyntaxError as e:
                print(f"ERR line {e.lineno}: {fpath}")
                bad += 1
print("All clean." if bad == 0 else f"\n{bad} corrupted!")
