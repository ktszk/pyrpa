//文章フォーマット設定
#set text(lang: "ja")
#set text( font: ("Times New Roman","Yu Mincho"), size: 11pt) //全体のフォントサイズと英語フォントの設定
#let heading_font(body)={
  set text(font: ("Arial", "Yu Gothic"))
  body
}
#set page(paper: "a4",margin: (x:2cm, y:2cm),)
#set math.equation(numbering: numbering.with("(1)"), supplement: "式")
//外部パッケージ
#import "@preview/physica:0.9.3": *

= ハミルトニアンの対称性とグリーン関数への影響
しょっちゅう使う割には毎度導出しているので, すぐ確認するように纏めた。基本的には周期性のある場合を考えています。
また軌道は実関数軌道を想定しています。複素軌道を用いる場合はスピン同様時間反転による符号の変化を考慮してください。
== エルミート性のみを考慮した時に現れる対称性
=== ハミルトニアン
ハミルトニアンは(最近は非エルミート系の議論もあるが, )通常エルミートであるので次の対称性を持つ
$ hat(H)^(dagger)=hat(H) $
波数で対角的なとき, これは各波数におけるハミルトニアン$H(k)$でも成り立つ為, 
各波数におけるWannier関数や軌道を基底とするハミルトニアンは次の対称性を持つ
$ hat(H)(k)=hat(H)^(dagger)(k) $
$ H^(l m)(k)=[H^(m l)(k)]^* $
強束縛模型で考えると
$ hat(H)(k)=sum_r hat(t)(r)exp(i k dot r) $
なのでホッピングは自動的に
$ [hat(t)(r)]^dagger=hat(t)(-r) $
を満たすこととなる。
=== 松原グリーン関数
相互作用の無い時の松原グリーン関数の定義は
$ hat(G)_0(k,i epsilon_m)&=(i epsilon_m hat(I) - hat(H)(k))^(-1)\
&=hat(U)(k)[i epsilon_m hat(I)-hat(E)(k)]^(-1)hat(U)^(dagger)(k) $
$ G_0^(l l')(k,i epsilon_m)=sum_n (U^(l n)(k)(U^(dagger))^(n l')(k))/(i epsilon_m -xi_n (k)) $
なので, 上記のハミルトニアンのエルミート性から以下の対称性が導かれる。
$ hat(G)_0^(dagger)(k,i epsilon_m)&=[(i epsilon_m hat(I) - hat(H)(k))^(-1)]^(dagger)\
&=(-i epsilon_m hat(I) - hat(H)^(dagger)(k))^(-1)\
&=hat(G)_0(k,-i epsilon_m) $
$ [G_0^(l l')(k,i epsilon_m)]^(*)= G_0^(l' l)(k,-i epsilon_m) $
通常自己エネルギーも同様の対称性を持つので, 相互作用による自己エネルギーを考慮した$G(k,i epsilon_n)$も同様の対称性を持つ
=== 既約感受率
pyrpaでは既約感受率を, 全BZの$k$点数$N_k$と温度$T$($k_B=1$)を使って
$ chi_(0)^(l_1,l_2,l_3,l_4)(q,i omega_n)=-T/N_k sum_(k,i epsilon_m) G^(l_1,l_3)(k+q,i(epsilon_m+omega_n))G^(l_4,l_2)(k,i epsilon_m) $
と定義している。頭のマイナスはフェルミオンループから来るもので, 例えば相互作用の無い1軌道系の静的一様極限だと各$k$の寄与が$-f'(xi_k)$($f$はフェルミ分布関数)になり, ちゃんと正の感受率になる。この定義に松原グリーン関数のエルミート性を使うと,
$ [chi_(0)^(l_1,l_2,l_3,l_4)(q,i omega_n)]^* &=[-T/N_k sum_(k,i epsilon_m) G^(l_1,l_3)(k+q,i(epsilon_m+omega_n))G^(l_4,l_2)(k,i epsilon_m)]^*\
&=-T/N_k sum_(k,i epsilon_m) [G^(l_1,l_3)(k+q,i(epsilon_m+omega_n))]^* [G^(l_4,l_2)(k,i epsilon_m)]^*\
&=-T/N_k sum_(k,-i epsilon_m) G^(l_3,l_1)(k+q,-i(epsilon_m+omega_n))G^(l_2,l_4)(k,-i epsilon_m)\
&=chi_0^(l_3,l_4,l_1,l_2)(q,-i omega_n) $
$l_1,l_2$及び$l_3,l_4$の軌道の足をペアに取り, 4階のテンソルから2階のテンソルへと射影してやると, 最終的に
$ [hat(chi)_0(q,i omega)]^dagger=hat(chi)_0(q,-i omega) $
のように, グリーン関数と同様の対称性が松原周波数方向で成り立つことが分かる。

同様の基底で相互作用バーテックス$hat(S),hat(C)$を表すと,
スピン/電荷感受率
$ hat(chi)_s&=(hat(I)-hat(chi)_0hat(S))^(-1)hat(chi)_0=hat(chi)_0(hat(I)-hat(S)hat(chi)_0)^(-1)\
  hat(chi)_c&=(hat(I)+hat(chi)_0hat(C))^(-1)hat(chi)_0=hat(chi)_0(hat(I)+hat(C)hat(chi)_0)^(-1) $
は既約感受率と同様の対称性を持つことになるので
$ [hat(chi)_s (q,i omega_n)]^dagger&=hat(chi)_s (q,-i omega_n)\
  [hat(chi)_c (q,i omega_n)]^dagger&=hat(chi)_c (q,-i omega_n) $
を満たす。

また, 既約関数は$k'=k+q,epsilon'_m=epsilon_m+omega_n$と置き,式変形を行うと 
$ chi_(0)^(l_1,l_2,l_3,l_4)(q,i omega_n)&=-T/N_k sum_(k,i epsilon_m) G^(l_1,l_3)(k+q,i(epsilon_m+omega_n))G^(l_4,l_2)(k,i epsilon_m)\
&=-T/N_k sum_(k',i epsilon'_m) G^(l_1,l_3)(k',i epsilon'_m)G^(l_4,l_2)(k'-q,i(epsilon'_m-omega_n))\
&=-T/N_k sum_(k',i epsilon'_m)G^(l_4,l_2)(k'-q,i(epsilon'_m-omega_n))G^(l_1,l_3)(k',i epsilon'_m)\
&=chi_(0)^(l_4,l_3,l_2,l_1)(-q,-i omega_n) $
も成り立つ。
以上より既約感受率が満たす対称性は
$ chi_(0)^(l_1,l_2,l_3,l_4)(q,i omega_n)=chi_(0)^(l_4,l_3,l_2,l_1)(-q,-i omega_n)
=(chi^*_(0))^(l_3,l_4,l_1,l_2)(q,-i omega_n)=(chi^*_(0))^(l_2,l_1,l_4,l_3)(-q,i omega_n) $
これはスピン/電荷感受率も満たす。この対称性は二体の電子間相互作用が満たすべき対称性なので, 感受率は電子間の相互作用として用いる事が出来る。

この得られたグリーン関数と二体の相互作用の対称性を用いると, 自己エネルギーもグリーン関数と同様の対称性を持つことが分かる。

$ [hat(Sigma)(k,i epsilon_m)]^dagger=hat(Sigma)(k,-i epsilon_m) $
=== ギャップ関数・異常グリーン関数
松原方向の議論を行う前にBCSにおけるギャップ関数の対称性を考える。
一般的に超伝導ギャップは$bold(d)$ベクトルを用いて
$ Delta^(l m)(k)=(d^(l m)_0 (k) sigma_0+bold(d)^(l m)(k)dot bold(sigma))i sigma_y $
と表せる。これをスピンに関する行列で書き直すと,
$ Delta^(l m)(k)=mat(-d^(l m)_x (k)+i d^(l m)_y (k),d^(l m)_0 (k)+d^(l m)_z (k);-d^(l m)_0 (k)+d^(l m)_z (k),d^(l m)_x (k)+i d^(l m)_y (k)) $
ギャップ関数の大元が$Delta^(l m)_(sigma,sigma')(k)=expval(c^l_(k,sigma)c^m_(-k,sigma'))$であることを思い出すと, 
$ Delta^(l m)_(sigma,sigma')(k)&=expval(c^l_(k,sigma)c^m_(-k,sigma'))=-expval(c^m_(-k,sigma')c^l_(k,sigma))=-Delta^(m l)_(sigma',sigma)(-k) $
よって$bold(d)$ベクトルは
$ d_0(k)=d^T_0(-k),\
bold(d)(k)=-bold(d)^T (-k) $
を満たす。

異常グリーン関数と超伝導ギャップ(異常自己エネルギー)はBCSハミルトニアンの非対角項に対応するので, エルミート性から自身のみの対称性を議論するのは困難, 
ギャップのスピン,パリティ, 松原の対称性によって, これらの対称性は決まる。
一方共役函数同士に関してはある程度の対称性がある。
異常グリーン関数(とその複素共役)は定義より
$ F_(alpha,beta)(k,tau)=-expval(T_tau [c_(k,alpha)(tau),c_(-k,beta)(0)])\
F^dagger_(alpha,beta)(k,tau)=-expval(T_tau [c^dagger_(-k,alpha)(tau),c^dagger_(k,beta)(0)]) $
この形から分かるように異常グリーン関数は演算子の入れ替えに対する反対称性をもつそのため波数, 松原周波数表記の場合でも,
$ F_(alpha,beta)(k,i epsilon_n)=-F_(beta,alpha)(-k,-i epsilon_n)\
F^dagger_(alpha,beta)(k,i epsilon_n)=-F^dagger_(beta,alpha)(-k,-i epsilon_n) $<psym>
シングレット, トリプレットに対応する異常グリーン関数を考えると, 転置時のスピンの入れ替わりの影響によって
$ F_s (k,i epsilon_n)=F^T_s (-k,-i epsilon_n)\
F_t (k,i epsilon_n)=-F^T_t (-k,-i epsilon_n) $
と言う対称性を最低限持つことが分かる。ギャップ関数が異常自己エネルギーであることから自明ではあるが, これは上の$bold(d)$の対称性を松原周波数にまで拡張した物に対応する。

== 時間反転対称性から来る対称性
=== ハミルトニアン
時間反転演算子$Theta=-i hat(sigma)_y hat(K)$を作用させると, $bold(r)arrow bold(r), bold(p)arrow -bold(p) (bold(k)arrow -bold(k)), sigma arrow macron(sigma)(-sigma)$と変換される。
ここで$hat(K)$は複素共役演算子で作用させると複素共役を返す。スピンを考えない場合$-i hat(sigma)_y$は無視できるため, 時間反転操作は複素共役を求めることに対応する。
基底が軌道(実球面調和関数)やスピンを含まないWannier関数なら時間反転による基底由来の符号の変化は起こらない(複素球面調和関数などの場合, 非対角項の符号が変わる可能性有)。
そのため先のハミルトニアンが時間反転対称性を持つとき以下の対称性を持つ。
$ hat(H)_(sigma,sigma')(k)=sigma sigma'hat(H)^*_(macron(sigma),macron(sigma)')(-k) $
これとエルミート性から
$ hat(H)_(sigma,sigma')(k)=sigma sigma'hat(H)^T_(macron(sigma)',macron(sigma))(-k) $
も成り立つ。$sigma,sigma'$はスピンの符号に対応する。
固有ベクトルを並べたユニタリー行列で議論しようとすると, 縮退がある時に固有ベクトルの選び方や位相の任意性が面倒になる。そこで固有値$xi$の固有空間への射影演算子$P_(xi)(k)$を使うことにする。時間反転は$k$の固有空間を$-k$の同じ固有値の固有空間に写すので
$ P_(xi)(-k)=Theta P_(xi)(k) Theta^(-1) $
となる。スピン$1/2$では$Theta^2=-1$なので, $k$と$-k$が同じ点になる時間反転不変運動量では, 状態とその時間反転が直交して必ず2重に縮退する(クラマース縮退)。射影演算子で書いておけば, こういう縮退があっても基底や位相の取り方を気にしなくて済む。
スピンの依存性が無視できる時は, 実軌道基底なら
$ hat(H)(k)=hat(H)^dagger (k)=hat(H)^* (-k)=hat(H)^T (-k) $
となる。

時間反転対称性があるとき, ホッピングは次の関係を満たす。
$ hat(t)_(sigma,sigma')(r)=sigma sigma'hat(t)^*_(macron(sigma),macron(sigma)')(r) $
そのため, スピンが丸い系では$hat(t)(r)=hat(t)^* (r)$を満たすので, ホッピングは実数になる。
=== 松原グリーン関数
相互作用の無いグリーン関数は, 先の射影演算子を使うと
$ G_0(k,i epsilon_m)=sum_(xi) P_(xi)(k)/(i epsilon_m-xi) $
と書ける(和は異なる固有値について取る)。これに時間反転を作用させると, $P_(xi)(k)$は$P_(xi)(-k)$に移り, 時間反転は反ユニタリなので分母の$i epsilon_m$は$-i epsilon_m$になる。自己エネルギーも時間反転対称性を持っていれば, Dyson方程式を通して相互作用のある$G$も同じように変換される。成分で書くと
$ G^(l,l')_(sigma,sigma')(k,i epsilon_m)&=sigma sigma'[G^(l,l')_(macron(sigma),macron(sigma)')(-k,-i epsilon_m)]^*\
&=sigma sigma'G^(l',l)_(macron(sigma)',macron(sigma))(-k,i epsilon_m) $
よってスピンが丸いときには
$ hat(G)(k,i epsilon_m)=hat(G)^dagger (k,-i epsilon_m)=hat(G)^* (-k,-i epsilon_m)=hat(G)^T (-k,i epsilon_m) $
という対称性を松原グリーン関数は持つ。
=== 既約感受率
既約感受率に関しても同じ議論を行うと, 
$ (chi_(0))^(l_1,l_2,l_3,l_4)_(sigma_1,sigma_2,sigma_3,sigma_4)(q,i omega_n)&=-T/N_k sum_(k,i epsilon_m) G^(l_1,l_3)_(sigma_1,sigma_3)(k+q,i(epsilon_m+omega_n))G^(l_4,l_2)_(sigma_4,sigma_2)(k,i epsilon_m)\
&=-T/N_k sigma_1 sigma_2 sigma_3 sigma_4 sum_(k,i epsilon_m) [G^(l_1,l_3)_(macron(sigma)_1,macron(sigma)_3)(-k-q,-i(epsilon_m+omega_n))]^* [G^(l_4,l_2)_(macron(sigma)_4,macron(sigma)_2)(-k,-i epsilon_m)]^* \
&=sigma_1 sigma_2 sigma_3 sigma_4 [(chi_(0))^(l_1,l_2,l_3,l_4)_(macron(sigma)_1,macron(sigma)_2,macron(sigma)_3,macron(sigma)_4)(-q,-i omega_n)]^* \
&=sigma_1 sigma_2 sigma_3 sigma_4 (chi_(0))^(l_3,l_4,l_1,l_2)_(macron(sigma)_3,macron(sigma)_4,macron(sigma)_1,macron(sigma)_2)(-q,i omega_n) \
&=sigma_1 sigma_2 sigma_3 sigma_4 [(chi_(0))^(l_4,l_3,l_2,l_1)_(macron(sigma)_4,macron(sigma)_3,macron(sigma)_2,macron(sigma)_1)(q,i omega_n)]^* \
&=sigma_1 sigma_2 sigma_3 sigma_4 (chi_(0))^(l_2,l_1,l_4,l_3)_(macron(sigma)_2,macron(sigma)_1,macron(sigma)_4,macron(sigma)_3)(q,-i omega_n) $
となる。スピンが丸いときにはグリーン関数同様
$ hat(chi)_0 (q,i omega_n)=hat(chi)^dagger_0 (q,-i omega_n)=hat(chi)^*_0 (-q,-i omega_n)=hat(chi)^T_0 (-q,i omega_n) $
を満たす。同様の議論は自己エネルギーやスピン/電荷感受率でも行える。
より正確に対称性を考えると, スピンが丸いときの既約感受率は
$ chi_(0)^(l_1,l_2,l_3,l_4)(q,i omega_n)&=(chi^*_(0))^(l_3,l_4,l_1,l_2)(q,-i omega_n)=(chi^*_(0))^(l_1,l_2,l_3,l_4)(-q,-i omega_n)=chi_(0)^(l_3,l_4,l_1,l_2)(-q,i omega_n)\
&=chi_(0)^(l_4,l_3,l_2,l_1)(-q,-i omega_n)=(chi^*_(0))^(l_2,l_1,l_4,l_3)(-q,i omega_n)\
&=(chi^*_(0))^(l_4,l_3,l_2,l_1)(q,i omega_n)=chi_(0)^(l_2,l_1,l_4,l_3)(q,-i omega_n) $

時間反転対称性は超伝導ギャップや異常グリーン関数の対称性にも影響を与える。
通常の超伝導の議論を行う際は時間反転対称性を考慮する。(時間反転対称性を破った議論はFFLOの時などは必要)

=== ギャップ関数・異常グリーン関数
BCSギャップ関数
$ Delta^(l m)(k)=(d^(l m)_0 (k) sigma_0+bold(d)^(l m)(k)dot bold(sigma))i sigma_y $
に時間反転演算子を作用させると, 
$ hat(Theta)^(-1)Delta^(l m)(k)hat(Theta)&=hat(K)i hat(sigma)_y (d^(l m)_0 (k) 
sigma_0+bold(d)^(l m)(k)dot bold(sigma))i sigma_y (-i hat(sigma)_y) hat(K)\
&=i hat(sigma)_y hat(K)(d^(l m)_0 (k) sigma_0+bold(d)^(l m)(k)dot bold(sigma))hat(K) $
これを行列で表すと
$ hat(Theta)^(-1)Delta^(l m)(k)hat(Theta)=mat(d^(* l m)_x (k)-i d^(* l m)_y (k),
d^(* l m)_0 (k)-d^(* l m)_z (k);-d^(* l m)_0 (k)-d^(*l m)_z (k),
-d^(*l m)_x (k)-i d^(* l m)_y (k)) $
と表せる。ギャップ関数には全体に位相$e^(i phi)$を掛ける自由度があるので, 正確には「時間反転で不変になるように位相を選べば」という但し書きが付くが, そう選んでおけば時間反転対称な超伝導状態では$hat(Theta)^(-1)Delta^(l m)(k)hat(Theta)=Delta^(l m)(-k)$を満たすので,
$bold(d)$ベクトルは
$ d_0(k)=d^*_0(-k),\
bold(d)(k)=-bold(d)^* (-k) $
を満たす。これとギャップの持つ対称性$Delta (k)=-Delta^T (-k)$を用いると, 
$ d_0(k)&=d^T_0(-k)=d^*_0(-k),\
bold(d)(k)&=-bold(d)^T (-k)=-bold(d)^* (-k) $
となるので, 
$ d_0(k)&=d_0^dagger (k),\
bold(d)(k)&=bold(d)^dagger (k) $
を満たす。つまりこの位相の取り方なら, 軌道対角の$d_0^(l l), d_x^(l l), d_y^(l l), d_z^(l l)$は実数になる。ただしスピンの行列に戻すと, 例えば$Delta_(arrow.t,arrow.t)^(l l)=-d_x^(l l)+i d_y^(l l)$のように$d_y$は虚部として出てくるので, ギャップの行列要素そのものが実数になるわけではない点に注意。
時間反転を破る状態としては, $p_x+i p_y$のように運動量空間で位相が巻くカイラル超伝導の他に, 多バンドの$s+i s$のようにバンド間の相対位相で時間反転を破るものもある。

松原周波数依存性を考慮した場合, 時間反転演算子によって$(k,i epsilon_m)arrow (-k,-i epsilon_m)$と変換されるため, ギャップ関数は
$ Delta^(l m)_(sigma, sigma ')(k,i epsilon_m)=sigma sigma' Delta^(* l m)_(macron(sigma), macron(sigma)')(-k,-i epsilon_m) $<TSRgap>
と言う対称性をみたす。これと交換関係からギャップ関数は
$ Delta^(l m)_(sigma, sigma ')(k,i epsilon_m)=-sigma sigma' Delta^(* m l)_(macron(sigma)', macron(sigma))(k,i epsilon_m) $
を満たす。この条件を用いるとsingletのギャップ関数は
$ Delta^(l m)_(s)(k,i epsilon_m)&=Delta^(* m l)_(s)(k,i epsilon_m) $
を満たし, 各$(k,i epsilon_m)$成分毎では軌道に対してエルミート対称性を持つ。
なので, 先の位相の取り方ならsingletの軌道対角成分は実数になる。ただしバンド表示に移してギャップの位相を比べる時は, $k$の状態と$-k$にいる時間反転の相方の状態の位相の取り方も揃えておかないと, 見かけの位相が出てくるので注意。
tripletにおいては$d$ベクトルが同様の性質を持つようになる。また異常グリーン関数も同じ性質を持つ。

ここで気をつけるべき事として, 実は時間反転対称性はそれだけではギャップ関数のパリティを決定しない。
あくまで満たすべき対称性は @psym,@TSRgap だけである。そのため, 周波数に対しての偶奇性が, 決まらないと, パリティの偶奇性も決まらない。
一般的には静的な安定性に作用するため, フェルミ準位で大きなギャップが開く偶周波数超伝導体が発現する。

pyrpaの線形Eliashberg方程式では異常グリーン関数を$F(k,i epsilon)=-G(k,i epsilon) Delta(k,i epsilon) G^T(-k,-i epsilon)$としているので, 成分で書くと
$ F_(alpha,beta,s,s')(k,i epsilon)=-sum_(a,b,sigma,sigma')G_(alpha,a,s,sigma)(k,i epsilon)Delta_(a,b,sigma,sigma')(k,i epsilon)G_(beta,b,s',sigma')(-k,-i epsilon) $
と書き表せる。この時, 時間反転に対するグリーン関数の対称性を用いる事で,
$ F_(alpha,beta,s,s')(k,i epsilon)=-sum_(a,b,sigma,sigma')sigma' s'G_(alpha,a,s,sigma)(k,i epsilon)Delta_(a,b,sigma,sigma')(k,i epsilon)G^*_(beta,b,macron(s'),macron(sigma'))(k,i epsilon) $
と書き直すことが出来る。特にスピンの丸い系では
$ F_(alpha,beta)(k,i epsilon)=-sum_(a,b)G_(alpha,a)(k,i epsilon)Delta_(a,b)(k,i epsilon)G^*_(beta,b)(k,i epsilon) $
となる。
== 時間反転もうちょっと詳しい話
スピン非対角まで考慮したハミルトニアンは, パウリ行列で分解することができる。$hat(sigma)_x,hat(sigma)_y,hat(sigma)_z$に対応する成分を$hat(g)_x,hat(g)_y,hat(g)_z$と表すと, ハミルトニアンは
$ hat(H)(k)&=hat(H)_0(k)hat(sigma)_0+hat(bold(g))(k)dot hat(bold(sigma))\
&=hat(H)_0(k)hat(sigma)_0+hat(g)_x (k)hat(sigma)_x+hat(g)_y (k)hat(sigma)_y+hat(g)_z (k)hat(sigma)_z $
スピンを$2times 2$の行列で表すと上のハミルトニアンは
$ hat(H)(k)=mat(hat(H)_0 (k)+hat(g)_z (k), hat(g)_x (k)-i hat(g)_y (k); hat(g)_x (k)+i hat(g)_y (k),hat(H)_0 (k)-hat(g)_z (k)) $
これに時間反転演算子を作用させると
$ hat(Theta)^(-1) hat(H)(k) hat(Theta)&=hat(K)mat(0,1;-1,0)hat(H)(k)mat(0,-1;1,0)hat(K)\
&=mat(hat(H)^*_0 (k)-hat(g)^*_z (k), -(hat(g)^*_x (k)-i hat(g)^*_y (k)); -(hat(g)^*_x (k)+i hat(g)^*_y (k)),hat(H)^*_0 (k)+hat(g)^*_z (k)) $
となる。時間反転対称性があるときは, これが
$ hat(H)(-k)=mat(hat(H)_0 (-k)+hat(g)_z (-k), hat(g)_x (-k)-i hat(g)_y (-k); hat(g)_x (-k)+i hat(g)_y (-k),hat(H)_0 (-k)-hat(g)_z (-k)) $
と等価なので各成分は
$ hat(H)_0(k)&=hat(H)^*_0 (-k)=hat(H)^T_0 (-k)\
hat(bold(g))(k)&=-hat(bold(g))^* (-k)=-hat(bold(g))^T (-k) $
を満たす。
以前のスピンが丸い系での議論は$H_0 (k)$のみを考慮する場合に対応する。

スピンを考慮した系で感受率を求める場合, スピンを含む基底での相互作用バーテックスを$hat(V)$として, まず相互作用を考慮した応答関数
$ hat(chi)&=(hat(I)-hat(chi)_0hat(V))^(-1)hat(chi)_0=hat(chi)_0(hat(I)-hat(V)hat(chi)_0)^(-1) $
を求める。なおFortran側では引数`Vmat`$=-hat(V)$を渡して$(hat(I)+hat(chi)_0 "Vmat")hat(chi)=hat(chi)_0$を解いているので, 符号の向きに注意。
後はここからスピン/電荷感受率を取り出す。前節の$G^(l_1,l_3)G^(l_4,l_2)$という添字の付け方だと, $chi_(1,2,3,4)$は$c_2^dagger c_1$と$c_3^dagger c_4$の相関になっている。軌道の添字を省略して書くと, 各チャンネルは
$ hat(chi)^(z z)_s&=1/4sum_sigma (hat(chi)_(sigma,sigma,sigma,sigma)-hat(chi)_(sigma,sigma,macron(sigma),macron(sigma)))\
hat(chi)^(+ -)_s&=hat(chi)_(arrow.b,arrow.t,arrow.b,arrow.t)\
hat(chi)^(- +)_s&=hat(chi)_(arrow.t,arrow.b,arrow.t,arrow.b)\
hat(chi)_c&=1/2sum_sigma (hat(chi)_(sigma,sigma,sigma,sigma)+hat(chi)_(sigma,sigma,macron(sigma),macron(sigma))) $
となる。pyrpaの`chispm`は$expval(S^- S^+)$の方のチャンネルで, スピン回転対称な常磁性状態なら$chi_s^(- +)=2 chi_s^(z z)$になる。

== 空間の対称性
空間の対称性は, 原子の内部座標や軌道にも影響を与えるので, 色々面倒くさい。
空間反転では$bold(r)arrow -bold(r), bold(p)arrow -bold(p) (bold(k)arrow -bold(k)), bold(sigma)arrow bold(sigma)$と変換される(スピンは軸性ベクトルなので変わらない)。
反転中心にあるサイトの軌道を考えると, 軌道自体が反転でパリティ分の符号を拾うので, 行列要素には両軌道のパリティの積が掛かる。$d$-$d$間や$p$-$p$間ならこの積は$+1$なので気にしなくて良いが, $d$-$p$間だと$-1$になるので符号が変わる。
多サイトの模型だともっと面倒で, symmorphicな空間群でも反転で$+bold(r)$と$-bold(r)$にある別々のサイトが入れ替わったりする。この場合のホッピングの反転は, 両端のサイトと軌道をそれぞれ反転先に写し, 必要なら格子並進でユニットセル内に戻して求める。
さらにnonsymmorphicな空間群では, らせん軸や映進面のように点群操作に分数並進がくっついた対称操作も出てくる。
同様のことは回転対称性や鏡面対称性を作用させた場合にも言え, 基底関数の$x<->y$の入れ替え等に対応した行列成分の入れ替えなどを考慮しないといけないので注意。

超伝導ギャップのパリティについても見ておく。簡単のため, 反転が全ての軌道に同じ符号で対角に作用する場合($d$軌道だけ, $p$軌道だけの模型など)を考える。ギャップのパリティを$eta_k=plus.minus 1$とすると$Delta(-k,i epsilon_n)=eta_k Delta(k,i epsilon_n)$なので, フェルミオンの交換則と合わせて
$ Delta(k,i epsilon_n)=-eta_k Delta^T(k,-i epsilon_n) $
が成り立つ。ここでの転置はスピンと軌道の両方に掛かっている。スピン部分はsingletなら反対称, tripletなら対称なので, スピン部分を片付けて軌道だけの転置を改めて$T$と書くと
$ Delta_s(k,i epsilon_n)&=eta_k Delta_s^T(k,-i epsilon_n)\
Delta_t(k,i epsilon_n)&=-eta_k Delta_t^T(k,-i epsilon_n) $
となる(tripletの方は$bold(d)$の各成分で成り立つ)。軌道対角成分を見ると, singletは偶周波数偶パリティ or 奇周波数奇パリティ, tripletは偶周波数奇パリティ or 奇周波数偶パリティになる。
パリティの違う軌道間の成分では, さらに両軌道のパリティの積が掛かる。また反転でサイトや軌道が入れ替わるような基底では, ギャップの両方の添字に反転の表現行列を作用させないといけない。
ただしWannier関数ベースの模型の場合, 複数の軌道が混成しているため, パリティが綺麗に決まらない場合があるので注意。

== 周期性が無い場合の対称性
不純物を含む系や合金などは周期性が無いためハミルトニアンは$k$に対して非対角な項を持つ。そのため, ハミルトニアンは,
$ hat(H)=sum_(k,k')sum_(alpha,beta)H_(alpha,beta)(k,k')hat(c)^dagger_(k,alpha)hat(c)_(k',beta) $
のような形となる。これは, ハミルトニアンのエルミート性から
$ H_(alpha,beta)(k,k')=H^*_(beta,alpha)(k',k) $
と言う対称性を持つ(非エルミートはしらん)。$H$のエルミート性から来ているので,この対称性は波数以外が基底の場合でも成り立つ。
例えば周期性が無い時のホッピングが持つ対称性は
$ t_(alpha,beta)(r_i,r_j)=t^*_(beta,alpha)(r_j,r_i) $
となる。通常は周期性があるので$r=r_j-r_i$を用いてホッピングを表す事になる。すると, 先に述べたような対称性が成り立つ。
二体の相互作用$V$が持つ対称性も, 交換関係とエルミート性から与えられるので, 二体の相互作用項を
$ H'=sum_(1,2,3,4)V^(1234)c^dagger_1 c^dagger_4 c_3 c_2 $
と置くと 
$ V^(1234)=V^(4321)=(V^*)^(2143)=(V^*)^(3412) $
は周期性の有無は関係なく成り立つ。

不純物を考慮した計算の不純物抜きの場合のように, 完全結晶を原始胞$M$個分のスーパーセルで計算すると, 縮約された波数$K$ごとに元の波数$M$個分のバンドが折り畳まれて出てくる。それぞれのエネルギーは元の波数での分散そのままなので, 単純に$M$重に縮退するわけではない。例えば格子定数1の1次元最近接鎖$E(k)=-2t cos k$を2倍周期で計算すると, $K=0$には$k=0,pi$が折り畳まれ, エネルギーはそれぞれ$-2t,+2t$となる。なので縮退しているかどうかは, 折り畳まれた準位のエネルギーを実際に比べて判断する必要がある。