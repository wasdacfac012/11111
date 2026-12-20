"""Recompute decimal display from saved verifier outputs. For proof replay use verify.py."""
import verify
verify.table(lambda d,row:(verify.HERE/'results'/f'{d}.verified').read_text())
