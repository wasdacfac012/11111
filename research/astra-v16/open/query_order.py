from pathlib import Path
exec(Path('search_switch.py').read_text().split('for q in [',1)[0])
s=Path('query_tensor.py').read_text()
s=s[:s.index('queries=')]+"""queries=['constrained traveling salesman problem precedence sequencing',
 'sequential ordering problem exact branch and bound',
 'precedence constraints minimum linear arrangement submodular ordering',
 'principal partition submodular decomposition parametric flow precedence scheduling',
 'parametric network flow scheduling Sidney decomposition']
"""+s[s.index('def run'):]
exec(s)
