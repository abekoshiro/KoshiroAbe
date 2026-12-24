%% ============================================================
%  demod_rx_ptr_lms.m  【受信復調：タイムリバーサル(PTR) ＋ NLMS-DFE】
%  実験 cut_data（25受波器, 500kHz, パスバンド）→ 星座図・BER。
%
%  流れ:
%   ① ch2-26を500k→200kリサンプル → DDC＋RRC整合 → ベースバンド25ch
%   ② 各chのチャネル応答 h_i を【既知symbolで推定】（相関法, データ帯）
%   ③ タイムリバーサル: Z = Σ_i rxbb_i ⊛ conj(flip(h_i))  （PTR集束）
%   ④ 既知系列で同期 → シンボルレートでサンプリング → 粗い周波数補正
%   ⑤ NLMS-DFE＋PLL（各スロット先頭600で周期再学習, データ区間は判定帰還）
%   ⑥ 復調(qpsk_gray_demod) → 星座図・OSNR・BER（s_dataと照合）
%
%  入力:  cut_data.mat（cut_data[samp×26], fs=500k）, sig_simple_seed00.mat（正解）
%  依存:  rrc_time_domain.m, qpsk_gray_demod.m, Signal Processing Toolbox(resample)
% ============================================================
rx_file='cut_data.mat'; gt_file='sig_simple_seed00.mat';
Alpha=0.25; Ncycle=30; fs_tx=200e3;
Nf=20; Nb=25; mu_pll=0.01;               % NLMS-DFE パラメータ
mu_tr=0.30;                              % 訓練区間の学習ステップ（大=速く収束）
mu_dd=0.03;                              % データ区間の追従ステップ（小=excess MSEを下げ星座を締める）
beta=-0.2;                               % 比例型: -1=NLMS, -0.2=IPNLMS（LMS系）
Lh_ms=8;                                 % チャネル推定の片側長 [ms]

%% ==== 読込・前処理（前段）====
Rr=load(rx_file); G=load(gt_file);
rx=Rr.cut_data; fs_rec=double(Rr.fs);
if size(rx,2)<size(rx,1), rxpb=double(rx(:,2:end)); else, rxpb=double(rx(2:end,:)).'; end
M=size(rxpb,2);
Fc=double(G.Fc); BW=double(G.BW); symbol=G.symbol(:); s_data=G.s_data; s_train=G.s_train(:);
SPS=round(fs_tx/BW); Nsym_tx=numel(symbol);
num_slot=size(s_data,2); data_len=size(s_data,1); train_len=numel(s_train); slot=train_len+data_len;
fprintf('受信 %dsamp×%dch fs=%.0f | Fc=%d BW=%d SPS=%d | %dスロット(train%d+data%d)\n',...
        size(rxpb,1),M,fs_rec,Fc,BW,SPS,num_slot,train_len,data_len);

%% ==== チャープ同期：データ先頭を確定（相関ピーク=チャープ末尾, +250ms）====
guard_after=0.25;
probe=double(G.probe(:));
replica=resample(probe,round(fs_rec),200000); Lr=length(replica);
pw0=sum(abs(rxpb).^2,1); [~,ics]=max(pw0); chs=rxpb(:,ics);
Lcc=size(rxpb,1)+Lr-1; Lpp=2^nextpow2(Lcc);
xcc=ifft(fft(chs,Lpp).*fft(flipud(replica),Lpp)); xcc=real(xcc(1:Lcc));
envc=abs(hilbert(xcc)); [~,pkc]=max(envc);           % 最強ピーク=本物のチャープ(末尾)
data_start_rec = pkc + round(guard_after*fs_rec);
data_start_200k= round(data_start_rec*fs_tx/fs_rec); % 200kベースバンドでのデータ先頭
fprintf('チャープ末尾=%d(%.4fs) → データ先頭=%d(%.4fs) @200k=%d\n',...
        pkc,pkc/fs_rec,data_start_rec,data_start_rec/fs_rec,data_start_200k);

% 500k→200k リサンプル
[pp,qq]=rat(fs_tx/fs_rec); rx2=resample(rxpb,pp,qq); N=size(rx2,1); t=(0:N-1).'/fs_tx;
% RRC
rrc=rrc_time_domain(BW,Ncycle,Alpha,fs_tx); bad=~isfinite(rrc);
if any(bad), val=Alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*Alpha))+(1-2/pi)*cos(pi/(4*Alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*SPS;
% DDC＋整合RRC（25ch）
rxbb=zeros(N+length(rrc)-1,M);
for i=1:M, rxbb(:,i)=conv(rx2(:,i).*exp(-1i*2*pi*Fc*t),rrc); end
Nb2=size(rxbb,1);

%% ==== ② チャネル推定（既知symbolで相関法, 全ch共通窓）====
% ★PTRが集束する条件: 全chを「共通の時間基準」で推定（ch毎に再センタリングしない）
Lest=min(slot, Nsym_tx);                         % 先頭1スロット分で推定
up=zeros(Lest*SPS,1); up(1:SPS:end)=symbol(1:Lest); txbb=conv(up,rrc);
Lp=2^nextpow2(Nb2+length(txbb)); Lcc=Nb2+length(txbb)-1;
CC=zeros(Lcc,M);
for i=1:M
    cc=ifft(fft(rxbb(:,i),Lp).*conj(fft(txbb,Lp)));   % rxbb ⋆ txbb ≈ g_eff_i
    CC(:,i)=cc(1:Lcc);
end
% 全chの相関和から共通参照遅延を決定（ch間の相対遅延を保持）
[~,pk0]=max(sum(abs(CC),2));
Lpre =round(1.5e-3*fs_tx);                        % 主到来の少し手前
Lpost=round(Lh_ms*1e-3*fs_tx);                    % 残響テール側
w0=max(1,pk0-Lpre); w1=min(Lcc,pk0+Lpost);
Hc=CC(w0:w1,:);                                   % 全ch共通窓 → 相対遅延を保持
pk_in_win=pk0-w0+1;                               % 窓内の主到来位置
Hc=Hc/(sqrt(sum(abs(Hc(:)).^2))+eps);             % 全体スケールのみ（ch間利得は保持=MRC的）
Lw=size(Hc,1);

%% ==== ③ タイムリバーサル（PTR合成）====
Lz=Nb2+Lw-1; Lp2=2^nextpow2(Lz); Z=zeros(Lp2,1);
for i=1:M
    g=conj(flipud(Hc(:,i)));                      % 時間反転共役（共通基準）
    Z=Z+fft(rxbb(:,i),Lp2).*fft(g,Lp2);
end
Z=ifft(Z); Z=Z(1:Lz);
% 集束診断（q関数）: q=Σ h_i ⊛ conj(flip h_i), 零遅延=index Lw
Lq=2*Lw-1; Q=zeros(Lp2,1);
for i=1:M, Q=Q+fft(Hc(:,i),Lp2).*fft(conj(flipud(Hc(:,i))),Lp2); end
Q=ifft(Q); Q=Q(1:Lq); tauq=((1:Lq).'-Lw)/fs_tx*1e3;   % ms, 0=零遅延
psr=10*log10(max(abs(Q))^2/ (mean(abs(Q([1:Lw-round(0.5e-3*fs_tx) Lw+round(0.5e-3*fs_tx):end])).^2)+eps));
fprintf('PTR集束: 主到来@ch相関 pk0=%d | q関数PSR≈%.1f dB（大きいほど集束良）\n',pk0,psr);

%% ==== ④ 同期（先頭スロットの訓練で整合, data_start近傍に限定）→ サンプリング ====
% PTR出力Zを既知trainingと整合相関 → 訓練先頭位置lag（先頭スロット内に探索を限定）
uptr=zeros(train_len*SPS,1); uptr(1:SPS:end)=s_train; txtr=conv(uptr,rrc);
Lc4=length(Z)+length(txtr)-1; Lp4=2^nextpow2(Lc4);
xc=ifft(fft(Z,Lp4).*conj(fft(txtr,Lp4))); xc=xc(1:Lc4);
w0s=max(1,data_start_200k); w1s=min(Lc4,data_start_200k+round(0.15*fs_tx)); % 先頭スロット内
[~,rel]=max(abs(xc(w0s:w1s))); lag=w0s-1+rel;       % 訓練波形の先頭位置
% 第1シンボルのピークは lag+gd（RRC群遅延）。その近傍で正確なシンボル位相を探索
best=-inf; off=lag+gd;
for o=lag : lag+2*gd+SPS
    if o<1, continue; end
    idx=o+(0:train_len-1)*SPS; if idx(end)>length(Z), break; end
    r=Z(idx); a=(s_train'*r)/(s_train'*s_train); if abs(a)<eps, continue; end
    v=sum(abs(s_train).^2)/max(sum(abs(s_train-r/a).^2),eps); if v>best, best=v; off=o; end
end
idxs=off+(0:Nsym_tx-1)*SPS; vmask=idxs>=1 & idxs<=length(Z);
Nsym=nnz(vmask); idxs=idxs(vmask); ps=Z(idxs); sym_tx=symbol(1:Nsym);
% トレーニング位置（各スロット先頭train_len）
is_tr=false(Nsym,1);
for k=0:num_slot-1, s0=k*slot; ii=s0+(1:train_len); ii=ii(ii<=Nsym); is_tr(ii)=true; end
% 粗い周波数補正（全trainingの位相傾き）
ph=unwrap(angle(ps(is_tr)./sym_tx(is_tr))); nn=find(is_tr);
pfit=polyfit(nn,ph,1); ps=ps.*exp(-1i*(pfit(1)*(1:Nsym).'+pfit(2)));
fprintf('同期 off=%d (training整合%.1fdB) | 周波数ずれ ~%.4f rad/symbol\n',off,10*log10(best),pfit(1));

%% ==== ⑤ NLMS-DFE＋PLL（周期再学習）====
[y,mse]=nlms_dfe(ps,sym_tx,is_tr,Nf,Nb,mu_tr,mu_dd,beta,mu_pll);

%% ==== ⑥ 評価（データ区間のみ, 全スロット）====
is_data=~is_tr;
sd=sym_tx(is_data); yd=y(is_data);
a=(sd'*yd)/(sd'*sd); yc=yd/a;
osnr=10*log10(sum(abs(sd).^2)/max(sum(abs(sd-yc).^2),eps));
bt=qpsk_gray_demod(yc); bref=qpsk_gray_demod(sd);
ber=mean(bt(:)~=bref(:));
fprintf('\n==== 復調結果（PTR＋NLMS-DFE, 全データ%dシンボル）====\n',numel(sd));
fprintf('  OSNR=%.2f dB | BER=%.4f（%d/%d bit）\n', osnr, ber, round(ber*numel(bt)), numel(bt));

%% ==== 図 ====
figure('Name','PTR+NLMS-DFE 復調','Position',[60 60 1150 720]);
subplot(2,3,1); plot(tauq, abs(Q)/max(abs(Q))); grid on;
xlim([-5 5]); xlabel('遅延[ms]'); ylabel('|q|(正規化)'); title(sprintf('PTR集束 q関数 PSR=%.1fdB（鋭いほど良）',psr));
subplot(2,3,2); plot(10*log10(movmean(abs(sym_tx-y).^2,51)+eps)); grid on;
xlabel('シンボル'); ylabel('MSE[dB]'); title('MSE学習曲線'); hold on;
yl=ylim; st=find(is_tr); plot([st st].',repmat(yl.',1,numel(st)),'g:');
subplot(2,3,3);
taud=((0:Lw-1)-pk_in_win)/fs_tx*1e3; mh=mean(abs(Hc),2); plot(taud, 20*log10(mh/max(mh)+eps)); grid on;
xlabel('遅延[ms]（0=主到来）'); ylabel('|h| [dB]'); title('推定CIR（25ch平均）＝実測マルチパス'); ylim([-40 0]);
subplot(2,3,4);
plot(real(yc),imag(yc),'.','MarkerSize',3); hold on; grid on; axis equal;
plot([1 -1 1 -1]/sqrt(2),[1 1 -1 -1]/sqrt(2),'r+','MarkerSize',12,'LineWidth',2);
title(sprintf('等化後 星座図 OSNR=%.1fdB BER=%.3f',osnr,ber)); L=2; xlim([-L L]); ylim([-L L]);
subplot(2,3,5);
pr=ps(is_data); pr=pr/((sd'*pr)/(sd'*sd));
plot(real(pr),imag(pr),'.','MarkerSize',3); hold on; grid on; axis equal;
plot([1 -1 1 -1]/sqrt(2),[1 1 -1 -1]/sqrt(2),'r+','MarkerSize',12,'LineWidth',2);
title('等化前（PTRのみ）星座図'); L=2; xlim([-L L]); ylim([-L L]);
subplot(2,3,6);
berslot=zeros(num_slot,1);
for k=0:num_slot-1
    s0=k*slot+train_len; ii=s0+(1:data_len); ii=ii(ii<=Nsym);
    if isempty(ii), continue; end
    b1=qpsk_gray_demod(y(ii)/a); b2=qpsk_gray_demod(sym_tx(ii)); berslot(k+1)=mean(b1(:)~=b2(:));
end
bar(0:num_slot-1,berslot); grid on; xlabel('スロット'); ylabel('BER'); title('スロット別BER');
sgtitle(sprintf('PTR＋NLMS-DFE（β=%.1f, Nf=%d, Nb=%d, μtr=%.2f/μdd=%.2f）全BER=%.4f',beta,Nf,Nb,mu_tr,mu_dd,ber),'FontWeight','bold');

%% ================= ローカル関数 =================
function [out,mse]=nlms_dfe(x,symbols,is_tr,Nf,Nb,mu_tr,mu_dd,beta,mu_pll)
% 単一チャネル 比例型NLMS-DFE＋PLL
%  訓練(is_tr=true): 既知symbolで学習, μ=mu_tr（大） → 速く収束
%  データ(is_tr=false): 判定帰還, μ=mu_dd（小） → excess MSEを抑え星座を締める
    N=length(x); w=zeros(Nf+Nb,1); w(1)=1; ff=zeros(Nf,1); fb=zeros(Nb,1); theta=0;
    out=zeros(N,1); mse=zeros(N,1); dlt=1e-3;
    for n=1:N
        ff=[x(n); ff(1:end-1)]; ffv=ff*exp(-1i*theta); u=[ffv; -fb]; y=w'*u; out(n)=y;
        d=sign(real(y))+1i*sign(imag(y));
        if is_tr(n), sref=symbols(n); fbn=symbols(n); mu=mu_tr; else, sref=d; fbn=d; mu=mu_dd; end
        e=sref-y; mse(n)=abs(e)^2;
        g=(1-beta)/(2*(Nf+Nb))+(1+beta)*abs(w)/(2*sum(abs(w))+dlt);   % 比例ゲイン
        w=w+mu*(g.*(conj(e)*u))/(dlt+real(u'*(g.*u)));                % 比例NLMS更新
        theta=theta+mu_pll*imag(y*conj(sref)); fb=[fbn; fb(1:end-1)];
    end
end
