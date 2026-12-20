from pathlib import Path
exec(Path('search_switch.py').read_text().split('for q in [',1)[0])
s=Path('query_tensor.py').read_text()
s=s[:s.index('queries=')]+"""queries=['precedence constrained travelling salesman problem global optimization lower bound',
 'sequential ordering problem precondition precedence relaxation',
 'scheduling minimum setup costs precedence constraints dynamic programming',
 'branch and bound precedence constraints guillotine orders',
 'joint marginals cycle packing linear ordering polytope']
"""+s[s.index('def run'):]
exec(s.replace('ThreadPoolExecutor(2)','ThreadPoolExecutor(1)'))
