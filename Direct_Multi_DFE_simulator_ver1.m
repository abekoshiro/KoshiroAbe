%% ============================================================
%  Direct_Multi_DFE_simulator_ver1.m
%  【直接マルチチャネルDFE版】PTR・サブアレイを使わず、生の受信機信号を
%  各受信機個別FF＋共有FBのマルチチャネルDFEで直接等化（Kida2026 Fig.2 忠実）。
%
%  なぜPTRをやめるか:
%    PTRは「多数の受信機」で集束する手法。受信機が少ない(5個)と q関数が潰れ、
%    ビームが残留ISIだらけで等化不能だった（静的でもMSEが収束しない）。
%    直接マルチチャネルDFEは各受信機を個別FFで等化＋空間合成するので、
%    PTR集束に依存せず、少受信機・反射多の環境に適する。
%
%  構成（各受信機 i を1チャネルとして）:
%    d̃(n) = Σ_i a_i^T q_i + b^T d̂,   q_i = ff_i·exp(-jθ_i)
%    ・各受信機の整合フィルタ出力をシンボル同期サンプル → 直接DFEへ
%    ・★判定遅延 Dly を導入：プリカーサISIをFFで扱えるようにする（標準DFE）
%    ・適応は NLMS / IPNLMS（β切替, γ=0）
%    ・OSNRは Kida2017 式5 準拠（内積スケーリングなし）
%
%  静的(ST) vs 時変(TV) を両方評価。依存: read_arrivals_asc.m, rrc_time_domain.m
%  前提: HandaiTank01_wave01..08.arr（run_wave_bellhop 済み）
% ============================================================
arr_base='HandaiTank01'; n_snap=8;
f_wave=1.0; T_wave=1/f_wave;
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000; alpha=0.5;
Ncycle=max(20,ceil(4.5/alpha)); SNR_dB=20; Lfrac=16;

%% ==== DFE ====
Nf=25; Nb=40; Dly=round(Nf/2);   % FF長/ch, FB長, 判定遅延（プリカーサ対策）
mu=0.2; mu_pll=0.01; Ntrain=600; delta=1e-3; Ntrials=10;
ALGOS={'NLMS','IPNLMS'}; BETA=[-1 -0.2]; nA=numel(ALGOS);
col=[0.2 0.3 0.8; 0.8 0.4 0.1];

%% ==== 読込・CIR構築 ====
Arr_all=cell(n_snap,1);
for k=1:n_snap
    fk=sprintf('%s_wave%02d.arr',arr_base,k);
    if ~isfile(fk), error('見つかりません: %s',fk); end
    [Arr_all{k},~]=read_arrivals_asc(fk);
end
Nrr=size(Arr_all{1},1); Nrz=size(Arr_all{1},2); NUM_RX=Nrr*Nrz; idx_sd=1;
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end
fprintf('【直接マルチチャネルDFE】受信機 M=%d（PTR/サブアレイなし）\n',NUM_RX);
fprintf('Nf=%d/ch Nb=%d 判定遅延Dly=%d | μ=%.2f | Rs=%d SNR=%ddB %d試行\n',Nf,Nb,Dly,mu,Rs,SNR_dB,Ntrials);
fprintf('比較: %s  各々【静的】vs【時変】\n\n',strjoin(ALGOS,' / '));

gmin=inf; Lmax=0;
for k=1:n_snap, for ch=1:NUM_RX
    d=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
    if ~isempty(d), gmin=min(gmin,min(d)); end
end, end
for k=1:n_snap, for ch=1:NUM_RX
    d=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
    if ~isempty(d), Lmax=max(Lmax,round(max(d)*Fs)+1); end
end, end
Lh=Lmax+2*Lfrac+4;
Hcir=cell(NUM_RX,1);
for ch=1:NUM_RX
    Hk=zeros(Lh,n_snap);
    for k=1:n_snap
        amp=Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr_all{k}(ch_rr(ch),ch_rz(ch),idx_sd).delay);
        v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
        if isempty(dl), continue; end
        Hk(:,k)=build_cir_frac(amp,dl*Fs+Lfrac,Lh,Lfrac);
    end
    Hcir{ch}=Hk;
end
Lblk=max(Sps,round(Fs*T_wave/64));
rrc=rrc_time_domain(Rs,Ncycle,alpha,Fs); bad=~isfinite(rrc);
if any(bad), val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

P_sig=zeros(nA,2,Ntrials); P_err=zeros(nA,2,Ntrials); BERv=zeros(nA,2,Ntrials);
syms_show=cell(nA,2); CH={'静的','時変'};

for it=1:Ntrials
    bits=randi([0 1],2*numSymbols,1); symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
    up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols; tx=conv(up,rrc); Ltx=length(tx);

    %% 各受信機を同期サンプル → 行列 R（numSymbols × M）, 静的/時変
    R_ST=zeros(numSymbols,NUM_RX); R_TV=zeros(numSymbols,NUM_RX);
    vST=false(NUM_RX,1); vTV=false(NUM_RX,1);
    for ch=1:NUM_RX
        Hk=Hcir{ch}; if all(Hk(:)==0), continue; end
        h1=Hk(:,1);
        rx_ST=fftconv(tx,h1);
        rx_TV=tv_channel(tx,Hk,Fs,T_wave,Lblk,n_snap);
        sp=mean(abs(rx_ST).^2); np=sp/10^(SNR_dB/10);
        L=max(length(rx_ST),length(rx_TV)); nz=sqrt(np/2)*(randn(L,1)+1i*randn(L,1));
        rx_ST(end+1:L)=0; rx_TV(end+1:L)=0;
        rxmfS=fftconv(rx_ST+nz,rrc); rxmfT=fftconv(rx_TV+nz,rrc);
        [rS,okS]=sync_sample(rxmfS,Sps,numSymbols,symbols,gd,Lmax,Ntrain);
        [rT,okT]=sync_sample(rxmfT,Sps,numSymbols,symbols,gd,Lmax,Ntrain);
        if okS, R_ST(:,ch)=rS; vST(ch)=true; end
        if okT, R_TV(:,ch)=rT; vTV(ch)=true; end
    end
    R_ST=R_ST(:,vST); R_TV=R_TV(:,vTV);
    Rset={R_ST,R_TV};
    ti=(Ntrain+1):(numSymbols-Dly);   % 判定遅延ぶん末尾を除く

    for ci=1:2
        R=Rset{ci};
        for ai=1:nA
            if isempty(R)
                P_sig(ai,ci,it)=1; P_err(ai,ci,it)=1e3; BERv(ai,ci,it)=0.5; continue;
            end
            y=mc_dfe_dd(R,symbols,Nf,Nb,mu,mu,BETA(ai),Ntrain,mu_pll,delta,Dly);
            if all(isfinite(y))
                s=symbols(ti); yy=y(ti);
                P_sig(ai,ci,it)=sum(abs(s).^2); P_err(ai,ci,it)=sum(abs(s-yy).^2);
                BERv(ai,ci,it)=mean([real(yy)>0,imag(yy)>0]~=[real(s)>0,imag(s)>0],'all');
                syms_show{ai,ci}=yy;
            else
                P_sig(ai,ci,it)=1; P_err(ai,ci,it)=1; BERv(ai,ci,it)=0.5;
            end
        end
    end
end

%% ==== 出力 ====
disp('==========================================================================');
fprintf(' 直接マルチチャネルDFE（PTRなし, M=%d受信機, 式5準拠OSNR, %d試行, SNR=%ddB）\n',NUM_RX,Ntrials,SNR_dB);
disp('==========================================================================');
for ci=1:2
    fprintf('--- %s チャネル ---\n',CH{ci});
    for ai=1:nA
        o_lin=10*log10(mean(squeeze(P_sig(ai,ci,:)))/mean(squeeze(P_err(ai,ci,:))));
        o_tr =10*log10(squeeze(P_sig(ai,ci,:))./squeeze(P_err(ai,ci,:)));
        fprintf('  %-8s : 線形平均 %6.2f / 中央値 %6.2f dB  失敗率 %3.0f%%  BER %.4f\n', ...
            ALGOS{ai}, o_lin, median(o_tr,'omitnan'), mean(o_tr<10|isnan(o_tr))*100, mean(BERv(ai,ci,:)));
    end
    fprintf('\n');
end

%% ==== 星座図（行=静的/時変, 列=2手法）====
qpsk=[1+1i,1-1i,-1+1i,-1-1i];
figure('Name','直接マルチチャネルDFE: 静的 vs 時変','Position',[60 60 330*nA 340*2]);
for ci=1:2
    for ai=1:nA
        o_lin=10*log10(mean(squeeze(P_sig(ai,ci,:)))/mean(squeeze(P_err(ai,ci,:))));
        vv=syms_show{ai,ci}; if isempty(vv)||~any(isfinite(vv)), vv=zeros(4,1); end
        subplot(2,nA,(ci-1)*nA+ai);
        plot(real(vv),imag(vv),'.','Color',col(ai,:),'MarkerSize',3); hold on;
        plot(real(qpsk),imag(qpsk),'r+','MarkerSize',12,'LineWidth',2); axis equal; grid on;
        L=max(3,ceil(max(abs([real(vv(:));imag(vv(:))]))+0.1)); if ~isfinite(L), L=3; end
        xlim([-L L]); ylim([-L L]);
        title(sprintf('%s / %s  OSNR=%.1fdB',ALGOS{ai},CH{ci},o_lin));
    end
end
sgtitle(sprintf('直接マルチチャネルDFE（M=%d, Nf=%d, Nb=%d, Dly=%d, μ=%.2f）',NUM_RX,Nf,Nb,Dly,mu),'FontWeight','bold');

%% ================= ローカル関数 =================
function [r,ok] = sync_sample(rxmf, Sps, numSymbols, symbols, gd, Lmax, Ntr)
% 整合フィルタ出力をシンボル同期サンプル（トレーニング相関で最良オフセット）
    [~,pk]=max(abs(rxmf));
    start=max(1, pk-round(2.5*gd)); maxoff=5*gd+Lmax+4*Sps;
    r=find_sample(rxmf,start,Sps,numSymbols,symbols,maxoff,Ntr);
    if isempty(r), ok=false; return; end
    tr=1:Ntr; a=(symbols(tr)'*r(tr))/(symbols(tr)'*symbols(tr));
    if abs(a)<eps||any(~isfinite(r)), ok=false; return; end
    r=r/a; ok=true;   % トレーニングで同相化・正規化
end

function out = mc_dfe_dd(X, symbols, Nf, Nb, mu_a, mu_b, beta, Ntrain, mu_pll, delta, Dly)
% マルチチャネル 比例型LMS-DFE＋判定遅延（NLMS/IPNLMS, γ=0）
%   out(n) は シンボル (n-Dly) の推定 → 末尾で整列して返す
    [N,K]=size(X); Ntap_main=min(Dly+1,Nf);
    A=zeros(Nf,K); for k=1:K, A(Ntap_main,k)=1/K; end   % 主タップを判定遅延位置に初期化
    b=zeros(Nb,1); FF=zeros(Nf,K); theta=zeros(1,K); dhat=zeros(Nb,1); out=zeros(N,1);
    for n=1:N
        FF=[X(n,:); FF(1:end-1,:)]; Q=FF.*exp(-1i*theta);
        yv=sum(A.*Q,1); dtil=sum(yv)+b.'*dhat; out(n)=dtil;
        d=sign(real(dtil))+1i*sign(imag(dtil));
        m=n-Dly;                                   % 推定対象シンボル
        if m>=1
            if m<=Ntrain, dref=symbols(m); else, dref=d; end
            e=dref-dtil;
            for k=1:K
                a=A(:,k); q=Q(:,k);
                g=(1-beta)/(2*Nf)+(1+beta)*abs(a)/(2*sum(abs(a))+delta);
                Gqc=g.*conj(q); nrm=real(q'*(g.*q))+delta;
                A(:,k)=a+mu_a*(e*Gqc/nrm);
            end
            g=(1-beta)/(2*Nb)+(1+beta)*abs(b)/(2*sum(abs(b))+delta);
            Gdc=g.*conj(dhat); nrmb=real(dhat'*(g.*dhat))+delta;
            b=b+mu_b*(e*Gdc/nrmb);
            theta=theta+mu_pll*imag(yv.*conj(dref));
            dhat=[d; dhat(1:end-1)];
        end
    end
    out=[out(Dly+1:end); zeros(Dly,1)];            % out(m)=シンボルmの推定に整列
end

function rx = tv_channel(tx, Hc, Fs, T_wave, Lblk, n_snap)
    Ltx=length(tx); Lh=size(Hc,1); rx=zeros(Ltx+Lh-1,1); nblk=ceil(Ltx/Lblk);
    for m=1:nblk
        a=(m-1)*Lblk+1; b=min(m*Lblk,Ltx); tc=((a+b)/2)/Fs;
        phi=2*pi*mod(tc,T_wave)/T_wave; h=cir_at_phase(Hc,phi,n_snap);
        c=fftconv(tx(a:b),h); rx(a:a+length(c)-1)=rx(a:a+length(c)-1)+c;
    end
end
function h = cir_at_phase(Hc, phi, n_snap)
    f=mod(phi,2*pi)/(2*pi)*n_snap; i0=floor(f); frac=f-i0;
    a=mod(i0,n_snap)+1; b=mod(i0+1,n_snap)+1; h=(1-frac)*Hc(:,a)+frac*Hc(:,b);
end
function h = build_cir_frac(amp, cs, Lh, L)
    h=zeros(Lh,1);
    for p=1:numel(amp)
        c=cs(p); m=(floor(c)-L:floor(c)+L).'; ok=m>=0 & m<=Lh-1; m=m(ok); if isempty(m), continue; end
        x=m-c; w=0.5*(1+cos(pi*x/(L+1))); h(m+1)=h(m+1)+amp(p)*(sinc(x).*w);
    end
end
function y = fftconv(a, b), n=length(a)+length(b)-1; y=ifft(fft(a(:),n).*fft(b(:),n)); end
function sym = find_sample(sig, start, Sps, numSymbols, symbols, maxoff, Ntr)
    bestd=0; best=-inf;
    for d=0:Sps:maxoff
        o=start+d; idx=o+(0:numSymbols-1)*Sps; if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; bestd=d; end
    end
    sym=[]; best=-inf;
    for d=bestd-Sps:bestd+Sps
        o=start+d; idx=o+(0:numSymbols-1)*Sps; if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr)); if v>best, best=v; sym=cand; end
    end
end
function v = osnr_of(cand, symbols)
    g0=(symbols'*cand)/(symbols'*symbols); if abs(g0)<eps, v=-inf; return; end
    cc=cand/g0; v=sum(abs(symbols).^2)/max(sum(abs(symbols-cc).^2),eps);
end
