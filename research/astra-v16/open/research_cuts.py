from pathlib import Path
s=Path('query_tensor.py').read_text()
s=s[:s.index('queries=')]+"""queries=['single machine scheduling precedence setup dynamic programming decomposition treewidth',
 'state of the art exact adaptive programming sequential ordering problem elimination frontier',
 'sequential ordering problem bounds time windows constrained Hamiltonian path arc fixing',
 'linear ordering minimum set feedback arc dynamic programming treewidth separation']
"""+s[s.index('def run'):]
exec(s.replace('ThreadPoolExecutor(2)','ThreadPoolExecutor(1)'))
