%% ============================================================
%  Wave_Sub_Multi_PropDFE_ver1.m  【集大成版】
%  波の時変チャネル × サブアレイPTR × マルチチャネルDFE × スパース比例型LMS。
%
%  これまでの全要素を統合:
%    ・時変チャネル : 8枚スナップショットを波位相で補間（Wave_TimeVarying）
%    ・PTR          : プローブ(冒頭)固定の整合フィルタ → サブアレイ合成
%    ・等化器       : マルチチャネルDFE（各ビーム個別FF+PLL, 共有FB）
%    ・適応         : スパース比例型LMS（Kida2026 式4-6）
%                     NLMS / IPNLMS / BL21IPNLMS を β,γ で切替
%    ・OSNR         : Kida2017 式5 準拠（内積スケーリングなし）
%
%  狙い: 「静的では γ が害（ablationで確認）」vs「時変・群スパースでは γ が益」の対照。
%        そのため FB を長く（Nb=40, Kブロック=10 → 1ブロック4タップ）してブロックを機能化。
%
%  比較: 各手法について【静的(snapshot1)】と【時変(ドップラー)】の両方を評価。
%  依存: read_arrivals_asc.m, rrc_time_domain.m
%  前提: JamTank_Arr_wave01..08.arr（run_wave_bellhop 済み）
% ============================================================
arr_base = 'JamTank_Arr'; n_snap = 8;

%% ==== ★波パラメータ（実験条件に合わせる）====
f_wave = 1.0;  T_wave = 1/f_wave;     % 造波機周波数[Hz]→波周期

%% ==== 信号 ====
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000;
alpha=0.25; Ncycle=max(20,ceil(4.5/alpha)); SNR_dB=20; Lfrac=16;

%% ==== サブアレイ・DFE ====
K_SUB_MAX = 8;
Nf=20; Nb=40; Kblk=10;          % ★FB長め＝ブロック機能化（1ブロック4タップ）
mu=0.2; gamma_reg=0.025; mu_pll=0.01; Ntrain=600; delta=1e-3;
Ntrials = 10;

%% ==== 3アルゴリズム（β,γで切替）====
ALGOS={'NLMS','IPNLMS','BL21IPNLMS'};
BETA =[ -1.0 , -0.2 ,  0.2 ];
GAMA =[  0.0 ,  0.0 , gamma_reg ];
USEBLK=[false, false, true ];
nA=numel(ALGOS);

%% ==== 全スナップショット読込 ====
Arr_all=cell(n_snap,1);
for k=1:n_snap
    fk=sprintf('%s_wave%02d.arr',arr_base,k);
    if ~isfile(fk), error('見つかりません: %s （先に run_wave_bellhop.m）',fk); end
    [Arr_all{k},~]=read_arrivals_asc(fk);
end
Nrr=size(Arr_all{1},1); Nrz=size(Arr_all{1},2); Nsd=size(Arr_all{1},3); NUM_RX=Nrr*Nrz;
K_SUB=min(K_SUB_MAX,NUM_RX);
ch_sub=min(K_SUB,ceil((1:NUM_RX)'/ceil(NUM_RX/K_SUB)))';
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end
fprintf('ARR %dch 音源%d スナップ%d | f_wave=%.2fHz(パケット%.2f周期)\n',NUM_RX,Nsd,n_snap,f_wave,(numSymbols/Rs)/T_wave);
fprintf('K=%d Nf=%d Nb=%d(ブロック%d→P=%d) μ=%.2f γ=%.3f | %d試行\n',K_SUB,Nf,Nb,Kblk,round(Nb/Kblk),mu,gamma_reg,Ntrials);
fprintf('比較: %s  各々【静的】vs【時変】\n\n',strjoin(ALGOS,' / '));

%% ==== RRC ====
rrc=rrc_time_domain(Rs,Ncycle,alpha,Fs); bad=~isfinite(rrc);
if any(bad), val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

% 格納: [手法 × {静的,時変} × 試行]
P_sig=zeros(nA,2,Ntrials); P_err=zeros(nA,2,Ntrials); BERv=zeros(nA,2,Ntrials);
syms_show=cell(nA,2);
CH={'静的','時変'};

idx_sd=1;
%% 共通最小遅延・CIR長（全スナップ共通）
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

%% 受信機×スナップショットCIR事前構築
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

for it=1:Ntrials
    bits=randi([0 1],2*numSymbols,1);
    symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
    up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols; tx=conv(up,rrc); Ltx=length(tx);
    plen=Ltx+3*Lh+4*length(rrc);
    sub_ST=zeros(plen,K_SUB); sub_TV=zeros(plen,K_SUB); sub_ac=zeros(plen,K_SUB);

    for ch=1:NUM_RX
        Hk=Hcir{ch}; if all(Hk(:)==0), continue; end
        h_probe=Hk(:,1); g=conj(flipud(h_probe));
        rx_ST=fftconv(tx,h_probe);
        rx_TV=tv_channel(tx,Hk,Fs,T_wave,Lblk,n_snap);
        sp=mean(abs(rx_ST).^2); np=sp/10^(SNR_dB/10);
        L=max(length(rx_ST),length(rx_TV)); nz=sqrt(np/2)*(randn(L,1)+1i*randn(L,1));
        rx_ST(end+1:L)=0; rx_TV(end+1:L)=0; rx_ST=rx_ST+nz; rx_TV=rx_TV+nz;
        zST=fftconv(fftconv(rx_ST,rrc),g); zTV=fftconv(fftconv(rx_TV,rrc),g); hac=fftconv(h_probe,g);
        si=ch_sub(ch);
        LzS=min(length(zST),plen); sub_ST(1:LzS,si)=sub_ST(1:LzS,si)+zST(1:LzS);
        LzT=min(length(zTV),plen); sub_TV(1:LzT,si)=sub_TV(1:LzT,si)+zTV(1:LzT);
        La =min(length(hac),plen); sub_ac(1:La,si) =sub_ac(1:La,si) +hac(1:La);
    end

    ti=(Ntrain+1):numSymbols;
    X_ST=get_beams(sub_ST,sub_ac,ch_sub,K_SUB,Sps,numSymbols,symbols,gd,Ntrain);
    X_TV=get_beams(sub_TV,sub_ac,ch_sub,K_SUB,Sps,numSymbols,symbols,gd,Ntrain);
    Xset={X_ST,X_TV};

    for ci=1:2
        X=Xset{ci};
        for ai=1:nA
            if isempty(X)
                P_sig(ai,ci,it)=1; P_err(ai,ci,it)=1e3; BERv(ai,ci,it)=0.5; continue;
            end
            y=mc_prop_dfe(X,symbols,Nf,Nb,Kblk,mu,mu,BETA(ai),GAMA(ai),USEBLK(ai),Ntrain,mu_pll,delta);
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
fprintf(' 集大成版: 波時変チャネル × サブアレイ×マルチch DFE × スパース比例型LMS\n');
fprintf('           f_wave=%.2fHz, SNR=%ddB, %d試行, 式5準拠OSNR\n',f_wave,SNR_dB,Ntrials);
disp('==========================================================================');
for ci=1:2
    fprintf('--- %s チャネル ---\n',CH{ci});
    for ai=1:nA
        o_lin=10*log10(mean(squeeze(P_sig(ai,ci,:)))/mean(squeeze(P_err(ai,ci,:))));
        o_tr =10*log10(squeeze(P_sig(ai,ci,:))./squeeze(P_err(ai,ci,:)));
        fprintf('  %-11s : 線形平均 %6.2f / 中央値 %6.2f dB  失敗率 %3.0f%%  BER %.4f\n', ...
            ALGOS{ai}, o_lin, median(o_tr,'omitnan'), mean(o_tr<10|isnan(o_tr))*100, mean(BERv(ai,ci,:)));
    end
    fprintf('\n');
end
fprintf('※狙い: 時変チャネルで BL21IPNLMS ≥ IPNLMS ≥ NLMS なら、群スパース正則化の効果が出た証拠。\n');
fprintf('        静的では BL21 の γ が効かない（ablation通り）はず。\n');

%% ==== 星座図（行=静的/時変, 列=3手法）====
qpsk=[1+1i,1-1i,-1+1i,-1-1i];
figure('Name','集大成版: 静的 vs 時変 × 3手法','Position',[60 60 330*nA 340*2]);
for ci=1:2
    for ai=1:nA
        o_lin=10*log10(mean(squeeze(P_sig(ai,ci,:)))/mean(squeeze(P_err(ai,ci,:))));
        vv=syms_show{ai,ci}; if isempty(vv)||~any(isfinite(vv)), vv=zeros(4,1); end
        subplot(2,nA,(ci-1)*nA+ai);
        plot(real(vv),imag(vv),'.','Color',[0.1 0.6 0.9],'MarkerSize',3); hold on;
        plot(real(qpsk),imag(qpsk),'r+','MarkerSize',12,'LineWidth',2); axis equal; grid on;
        lim=safelim(vv); xlim([-lim lim]); ylim([-lim lim]);
        title(sprintf('%s / %s\nOSNR=%.1fdB',ALGOS{ai},CH{ci},o_lin));
    end
end
sgtitle(sprintf('波時変チャネルでのスパース比例型LMS比較（f_{wave}=%.2fHz, Nb=%d/K=%d, μ=%.2f γ=%.3f）',f_wave,Nb,Kblk,mu,gamma_reg),'FontWeight','bold');

%% ================= ローカル関数 =================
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
function X = get_beams(sub_ptr,sub_ac,ch_sub,K_SUB,Sps,numSymbols,symbols,gd,Ntrain)
    X=zeros(numSymbols,K_SUB); valid=false(K_SUB,1);
    for s=1:K_SUB
        if all(sub_ac(:,s)==0), continue; end
        [~,pk]=max(abs(sub_ac(:,s)));
        beam=find_sample(sub_ptr(:,s),pk,Sps,numSymbols,symbols,3*gd+4*Sps,Ntrain);
        if isempty(beam), continue; end
        tr=1:Ntrain; a=(symbols(tr)'*beam(tr))/(symbols(tr)'*symbols(tr));
        if abs(a)<eps||any(~isfinite(beam)), continue; end
        if mean(abs(symbols(tr)-beam(tr)/a).^2)<3, X(:,s)=beam/a; valid(s)=true; end
    end
    X=X(:,valid);
end
function out = mc_prop_dfe(X, symbols, Nf, Nb, Kblk, mu_a, mu_b, beta, gamma, useblk, Ntrain, mu_pll, delta)
% マルチチャネル スパース比例型LMS-DFE（Kida2026 式4-6）
    [N,K]=size(X);
    A=zeros(Nf,K); for k=1:K, A(1,k)=1/K; end
    b=zeros(Nb,1); FF=zeros(Nf,K); theta=zeros(1,K); dhat=zeros(Nb,1); out=zeros(N,1);
    edges=round(linspace(0,Nb,Kblk+1));
    for n=1:N
        FF=[X(n,:); FF(1:end-1,:)]; Q=FF.*exp(-1i*theta);
        yv=sum(A.*Q,1); dtil=sum(yv)+b.'*dhat; out(n)=dtil;
        d=sign(real(dtil))+1i*sign(imag(dtil));
        if n<=Ntrain, dref=symbols(n); else, dref=d; end
        e=dref-dtil;
        for k=1:K
            a=A(:,k); q=Q(:,k);
            g=(1-beta)/(2*Nf)+(1+beta)*abs(a)/(2*sum(abs(a))+delta);
            Gqc=g.*conj(q); nrm=real(q'*(g.*q))+delta; upd=e*Gqc/nrm;
            if gamma>0
                f=a/(norm(a)+delta); proj=g.*f - Gqc*(sum(q.*g.*f)/nrm); upd=upd-gamma*proj;
            end
            A(:,k)=a+mu_a*upd;
        end
        g=(1-beta)/(2*Nb)+(1+beta)*abs(b)/(2*sum(abs(b))+delta);
        Gdc=g.*conj(dhat); nrmb=real(dhat'*(g.*dhat))+delta; updb=e*Gdc/nrmb;
        if gamma>0 && useblk
            gsub=zeros(Nb,1);
            for kk=1:Kblk, ii=edges(kk)+1:edges(kk+1); if isempty(ii), continue; end
                gsub(ii)=b(ii)/(norm(b(ii))+delta); end
            projb=g.*gsub - Gdc*(sum(dhat.*g.*gsub)/nrmb); updb=updb-gamma*projb;
        end
        b=b+mu_b*updb;
        theta=theta+mu_pll*imag(yv.*conj(dref)); dhat=[d; dhat(1:end-1)];
    end
end
function L = safelim(v)
    a=abs([real(v(:));imag(v(:))]); a=a(isfinite(a));
    if isempty(a), L=3; else, L=max(3,ceil(max(a))); end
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
