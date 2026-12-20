         if constexpr(Store){
            int na=l[a],nb=l[b];
            auto val=[&](int i,int j){
               auto& c=grid[i][j];
               return float(2*opt.thermal/m)*logf(max(1.e-8f,c.pa+c.pb));
            };
            for(int i=0;i<na;i++){
               int x=at[a][i];float end=val(i,nb)-val(i+1,nb);
               field->base[x]+=end;
               for(int j=0;j<nb;j++){
                  int y=at[b][j];if(tau[x][y]>=Forbidden*.5f)continue;
                  field->debit[x][y]+=val(i,j)-val(i+1,j)-end;
               }
            }
            for(int j=0;j<nb;j++){
               int y=at[b][j];float end=val(na,j)-val(na,j+1);
               field->base[y]+=end;
               for(int i=0;i<na;i++){
                  int x=at[a][i];if(tau[y][x]>=Forbidden*.5f)continue;
                  field->debit[y][x]+=val(i,j)-val(i,j+1)-end;
               }
            }
         }
