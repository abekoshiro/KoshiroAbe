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
Nf=20; Nb=25; mu_lms=0.3; mu_pll=0.01;   % NLMS-DFE パラメータ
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

%% ==== ② チャネル推定（既知symbolで, 相関法）====
Lest=min(slot, Nsym_tx);                        % 1スロットで推定
up=zeros(Lest*SPS,1); up(1:SPS:end)=symbol(1:Lest); txbb=conv(up,rrc);
Lh=round(Lh_ms*1e-3*fs_tx);                      % 片側長[サンプル]
Hc=zeros(2*Lh+1,M);
Lp=2^nextpow2(Nb2+length(txbb));
for i=1:M
    cc=ifft(fft(rxbb(:,i),Lp).*conj(fft(txbb,Lp)));   % rxbb ⋆ txbb ≈ h_i
    cc=cc(1:Nb2+length(txbb)-1);
    [~,pk]=max(abs(cc));
    w0=max(1,pk-Lh); w1=min(length(cc),pk+Lh);
    h=zeros(2*Lh+1,1); h((w0:w1)-pk+Lh+1)=cc(w0:w1);
    Hc(:,i)=h/ (norm(h)+eps);
end

%% ==== ③ タイムリバーサル（PTR合成）====
Lz=Nb2+size(Hc,1)-1; Lp2=2^nextpow2(Lz); Z=zeros(Lp2,1);
for i=1:M
    g=conj(flipud(Hc(:,i)));                      % 時間反転
    Z=Z+fft(rxbb(:,i),Lp2).*fft(g,Lp2);
end
Z=ifft(Z); Z=Z(1:Lz);
% 集束診断（q関数）: Σ h⊛conj(flip h)
Q=zeros(Lp2,1); for i=1:M, Q=Q+fft(Hc(:,i),Lp2).*fft(conj(flipud(Hc(:,i))),Lp2); end
Q=ifft(Q);

%% ==== ④ 同期（チャープで確定したdata_start周辺に限定）→ サンプリング ====
% Zにおける訓練先頭 ≈ data_start_200k + gd(RRC群遅延) + Lh(PTR整合中心)
c0=data_start_200k+gd; best=-inf; off=c0+Lh;
for o=max(1,c0-2*SPS) : c0+2*Lh+2*SPS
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
[y,mse]=nlms_dfe(ps,sym_tx,is_tr,Nf,Nb,mu_lms,beta,mu_pll);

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
subplot(2,3,1); tt=((1:length(Q))-length(Q)/2); plot(tt/fs_tx*1e3, abs(fftshift(Q))); grid on;
xlim([-5 5]); xlabel('遅延[ms]'); ylabel('|q|'); title('PTR集束 q関数（鋭いほど良）');
subplot(2,3,2); plot(10*log10(movmean(abs(sym_tx-y).^2,51)+eps)); grid on;
xlabel('シンボル'); ylabel('MSE[dB]'); title('MSE学習曲線'); hold on;
yl=ylim; st=find(is_tr); plot([st st].',repmat(yl.',1,numel(st)),'g:');
subplot(2,3,3);
taud=((0:size(Hc,1)-1)-Lh)/fs_tx*1e3; plot(taud, 20*log10(mean(abs(Hc),2)+eps)); grid on;
xlabel('遅延[ms]'); ylabel('|h| [dB]'); title('推定CIR（25ch平均）＝実測マルチパス'); ylim([-40 0]);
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
sgtitle(sprintf('PTR＋NLMS-DFE（β=%.1f, Nf=%d, Nb=%d, μ=%.2f）全BER=%.4f',beta,Nf,Nb,mu_lms,ber),'FontWeight','bold');

%% ================= ローカル関数 =================
function [out,mse]=nlms_dfe(x,symbols,is_tr,Nf,Nb,mu,beta,mu_pll)
% 単一チャネル 比例型NLMS-DFE＋PLL（is_trがtrueのシンボルで学習, 他は判定帰還）
    N=length(x); w=zeros(Nf+Nb,1); w(1)=1; ff=zeros(Nf,1); fb=zeros(Nb,1); theta=0;
    out=zeros(N,1); mse=zeros(N,1); dlt=1e-3;
    for n=1:N
        ff=[x(n); ff(1:end-1)]; ffv=ff*exp(-1i*theta); u=[ffv; -fb]; y=w'*u; out(n)=y;
        d=sign(real(y))+1i*sign(imag(y));
        if is_tr(n), sref=symbols(n); fbn=symbols(n); else, sref=d; fbn=d; end
        e=sref-y; mse(n)=abs(e)^2;
        g=(1-beta)/(2*(Nf+Nb))+(1+beta)*abs(w)/(2*sum(abs(w))+dlt);   % 比例ゲイン
        w=w+mu*(g.*(conj(e)*u))/(dlt+real(u'*(g.*u)));                % 比例NLMS更新
        theta=theta+mu_pll*imag(y*conj(sref)); fb=[fbn; fb(1:end-1)];
    end
end
