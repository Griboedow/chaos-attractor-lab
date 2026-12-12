// Cartesian dynamics of Case 2479. Replace the three polar equations
// with Taylor recurrences for all nine individual sine arguments.
#pragma once
const I pars[]={.1793668239925487,1.,-.7268687483116232,.4597898042823474,
                2.5422184179548406,.11038944602710599,-1.736630635085846,3.,-1.};
template<int N,class T> array<V<T>,N+1> series(V<T> a){
    array<V<T>,N+1> A;A[0]=a;
    T si[3][3][N],co[3][3][N],dq[3][3][N];
    for(int k=0;k<N;k++){
        for(int i=0;i<3;i++){
            int u=(i+1)%3,v=(i+2)%3;
            T arg[]={A[k][u],A[k][v],pars[7]*A[k][u]+pars[8]*A[k][v]};
            for(int j=0;j<3;j++){
                if(!k){
                    auto cs=trig(arg[j]+T(pars[4+j]));
                    co[i][j][0]=cs.first;si[i][j][0]=cs.second;
                }else{
                    auto s=si[i][j],c=co[i][j],w=dq[i][j];
                    w[k-1]=arg[j]*I(k);
                    c[k]=I(-1)*conv(s,w,k-1)*inverse(I(k));
                    s[k]=conv(c,w,k-1)*inverse(I(k));
                }
            }
            A[k+1][i]=((-pars[0])*A[k][i]+pars[1]*si[i][0][k]+pars[2]*si[i][1][k]+pars[3]*si[i][2][k])*inverse(I(k+1));
        }
    }
    return A;
}
