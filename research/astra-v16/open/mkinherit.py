from pathlib import Path
src=Path('emit.cpp').read_text()
start=src.index('    // Bidirectional elimination.')
end=src.index('    bool run(',start)
src=src[:start]+src[end:]
start=src.index('    auto vv=bestSol;')
end=src.index('   if(m->Dhi',start)
src=src[:start]+src[end:]
start=src.index('    inline float rowCondition(')
end=src.index('    // Fixed point for the tangent',start)
src=src[:start]+Path('inherit.inc').read_text()+src[end:]
src=src.replace('startFlow.value=0;', 'fill_n(startFlow.in,n+1,1.f);startFlow.value=0;')
start=src.index('        float rest=r0[l].in[j]')
end=src.index('    void filter()',start)
src=src[:start]+'''        float conditional=rowPart+reduced(l,j,a0[l].rem);
        pc.push_back({l,j,cost+float(tau)*influence*conditional,conditional,cost});
    }
'''+src[end:]
src=src.replace('ins.cond+=colCondition(ins.parent,parent.last,ins.j,parent.rem);','')
src=src.replace('   if(!ok)break;', '''   cerr<<"updates="<<m->updates<<" drift="<<m->drift<<"\\n";
   if(!ok)break;
#ifdef ONE
   break;
#endif
''')
Path('inherit.cpp').write_text(src)
