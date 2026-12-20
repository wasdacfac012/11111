"""Second blind group, invoked only after paired protocol completion."""
import audit_gaps as A
if __name__=='__main__':
 A.B=A.P/'tide';A.data=A.B/'blind';A.run=A.B/'formal';A.dest=A.P/'tide'/'audit'
 assert (A.run/'summary.json').is_file() and len(A.json.loads((A.B/'freeze.json').read_text())['cpus'])==4
 A.dest.mkdir(exist_ok=True);A.formal()
