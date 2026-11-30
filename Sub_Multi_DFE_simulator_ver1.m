%% ============================================================
%  Sub_Multi_DFE_simulator_ver1.m
%  サブアレイPTRビーム → マルチチャネルDFE（各ビーム個別FF＋個別PLL＋共有FB）。
%  適応アルゴリズムは【スパース比例型LMS】。NLMS / IPNLMS / BL21IPNLMS を1本で切替。
%
%  アルゴリズム出典:
%    Kida et al., Jpn. J. Appl. Phys. 65, 05SP16 (2026)
%    "Block sparse improved proportionate LMS based adaptive DFE ..."
%    更新式(4)(5)(6)に忠実。β,γ の設定で3手法を包含:
%      NLMS       : β=-1,   γ=0            （比例行列が単位 → 通常のNLMS）
%      IPNLMS     : β=-0.2, γ=0            （比例行列のみ）
%      BL21IPNLMS : β=+0.2, γ=0.025        （FF=L2平滑, FB=L2,1ブロックスパース正則化）
%
%  マルチチャネルDFE（論文Fig.2相当, 入力は本プロジェクトのサブアレイPTRビーム）:
%    d_til = Σ_i a_i^T q_i + b^T d_hat      （式2）
%    q_i   = ff_i · exp(-jθ_i)              （各ビーム個別のDPLL位相補償）
%    e     = d_ref - d_til                  （式1; 訓練=既知, 判定指向=決定値）
%
%  OSNRは Kida2017 式(5) に忠実（d_hat=DFE出力 y をそのまま, 内積スケーリングなし）。
%  受信側推定（ビーム同相化・タイミング）はトレーニング区間のみ（genie排除）。
%  依存: read_arrivals_asc.m, rrc_time_domain.m
% ============================================================
arr_file = 'JamTank_Arr_ver3.arr';    % ★使用中のARRに合わせる
[Arr, Pos] = read_arrivals_asc(arr_file);
Nrr=size(Arr,1); Nrz=size(Arr,2); Nsd=size(Arr,3); NUM_RX=Nrr*Nrz;
fprintf('ARR: 距離%d × 深度%d = %dch, 音源%d\n', Nrr,Nrz,NUM_RX,Nsd);

%% ==== 信号パラメータ ====
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000;
alpha  = 0.25;
Ncycle = 20; Ncycle = max(Ncycle, ceil(4.5/alpha));
SNR_dB = 20;
Lfrac  = 16;

%% ==== サブアレイ・マルチチャネルDFE ====
K_SUB = min(8, NUM_RX);
ch_sub = min(K_SUB, ceil((1:NUM_RX)'/ceil(NUM_RX/K_SUB)))';
Nf=20; Nb=20; Kblk=10;          % FF長/ch, FB長, FBブロック数（論文 K=10）
mu_a=0.2; mu_b=0.2;             % ステップ（論文 μ=0.2）
gamma_reg=0.025;               % 正則化（論文 γ=0.025, BL21のみ有効）
mu_pll=0.01; Ntrain=600; delta=1e-3;
Ntrials = 10;

%% ==== 比較する3アルゴリズム（β,γ で切替）====
ALGOS = {'NLMS','IPNLMS','BL21IPNLMS'};
BETA  = [ -1.0 , -0.2 ,  0.2 ];       % トレードオフ β
GAMA  = [  0.0 ,  0.0 , gamma_reg ];  % 正則化 γ（BL21のみ>0）
USEBLK= [ false, false, true ];       % FBブロックL2,1正則化を使うか
nA=numel(ALGOS);

fprintf('【サブアレイ→マルチチャネルDFE / スパース比例型LMS】\n');
fprintf('  K=%d Nf=%d/ch Nb=%d(Kブロック=%d) | μ=%.2f γ=%.3f | Rs=%d SNR=%ddB %d試行\n', ...
        K_SUB,Nf,Nb,Kblk,mu_a,gamma_reg,Rs,SNR_dB,Ntrials);
fprintf('  比較: %s（β=%s）\n\n', strjoin(ALGOS,' / '), mat2str(BETA));

ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end

%% ==== RRC（送受共用）====
rrc = rrc_time_domain(Rs, Ncycle, alpha, Fs);
bad=~isfinite(rrc);
if any(bad)
    val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha)));
    rrc(bad)=val; fprintf('  （RRC特異点 %d 点を補修）\n',nnz(bad));
end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

% 格納: 式5の信号/誤差電力, BER, |g0|（アルゴリズム×音源×試行）
P_sig=zeros(nA,Nsd,Ntrials); P_err=zeros(nA,Nsd,Ntrials);
BERv =zeros(nA,Nsd,Ntrials); G0m=nan(nA,Nsd,Ntrials);
syms_show=cell(nA,Nsd);

for idx_sd=1:Nsd
    gmin=inf; Lmax=0;
    for ch=1:NUM_RX
        d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
        if ~isempty(d), gmin=min(gmin,min(d)); end
    end
    for ch=1:NUM_RX
        d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
        if ~isempty(d), Lmax=max(Lmax, round(max(d)*Fs)+1); end
    end
    Lh = Lmax + 2*Lfrac + 4;

    for it=1:Ntrials
        %% 送信 QPSK → RRC
        bits=randi([0 1],2*numSymbols,1);
        symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
        up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols;
        tx=conv(up,rrc); Ltx=length(tx);

        ptr_buf_len=Ltx+3*Lh+4*length(rrc);
        sub_ptr=zeros(ptr_buf_len,K_SUB); sub_ac=zeros(ptr_buf_len,K_SUB);

        for ch=1:NUM_RX
            amp=Arr(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay);
            v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
            if isempty(dl), continue; end
            cs = dl*Fs + Lfrac;
            h  = build_cir_frac(amp, cs, Lh, Lfrac);
            rxBase=fftconv(tx,h);
            sp=mean(abs(rxBase).^2); np=sp/10^(SNR_dB/10);
            rxn=rxBase+sqrt(np/2)*(randn(size(rxBase))+1i*randn(size(rxBase)));
            rxmf=fftconv(rxn,rrc);
            g=conj(flipud(h));
            z=fftconv(rxmf,g); hac=fftconv(h,g);
            Lz=min(length(z),ptr_buf_len); La=min(length(hac),ptr_buf_len);
            si=ch_sub(ch);
            sub_ptr(1:Lz,si)=sub_ptr(1:Lz,si)+z(1:Lz);
            sub_ac(1:La,si) =sub_ac(1:La,si)+hac(1:La);
        end

        %% ビーム抽出（タイミング・同相化はトレーニング区間のみで推定）
        X=zeros(numSymbols,K_SUB); valid=false(K_SUB,1);
        for s=1:K_SUB
            if all(sub_ac(:,s)==0), continue; end
            [~,pk]=max(abs(sub_ac(:,s)));
            beam=find_sample(sub_ptr(:,s),pk,Sps,numSymbols,symbols,3*gd+4*Sps,Ntrain);
            if isempty(beam), continue; end
            tr=1:Ntrain;
            a=(symbols(tr)'*beam(tr))/(symbols(tr)'*symbols(tr));
            if abs(a)<eps||any(~isfinite(beam)), continue; end
            if mean(abs(symbols(tr)-beam(tr)/a).^2) < 3
                X(:,s)=beam/a; valid(s)=true;
            end
        end
        X=X(:,valid); Kv=size(X,2);
        ti=(Ntrain+1):numSymbols;

        for ai=1:nA
            if Kv==0
                P_sig(ai,idx_sd,it)=1; P_err(ai,idx_sd,it)=1e3; BERv(ai,idx_sd,it)=0.5;
                continue;
            end
            %% マルチチャネル スパース比例型LMS-DFE
            y=mc_prop_dfe(X,symbols,Nf,Nb,Kblk,mu_a,mu_b,BETA(ai),GAMA(ai),USEBLK(ai), ...
                          Ntrain,mu_pll,delta);
            if all(isfinite(y))
                [ps,pe,ber,g0]=eval_eq5(symbols,y,ti);
                P_sig(ai,idx_sd,it)=ps; P_err(ai,idx_sd,it)=pe; BERv(ai,idx_sd,it)=ber;
                G0m(ai,idx_sd,it)=abs(g0); syms_show{ai,idx_sd}=y(ti);
            else
                P_sig(ai,idx_sd,it)=1; P_err(ai,idx_sd,it)=1; BERv(ai,idx_sd,it)=0.5;
            end
        end
    end
end

%% ==== 集計・出力 ====
disp('==========================================================================');
fprintf(' サブアレイ→マルチチャネルDFE / スパース比例型LMS（式5準拠OSNR, %d試行, SNR=%ddB）\n',Ntrials,SNR_dB);
disp('==========================================================================');
for idx_sd=1:Nsd
    fprintf('【音源%d】\n',idx_sd);
    for ai=1:nA
        o_lin=10*log10(mean(P_sig(ai,idx_sd,:))/mean(P_err(ai,idx_sd,:)));
        o_tr =10*log10(squeeze(P_sig(ai,idx_sd,:))./squeeze(P_err(ai,idx_sd,:)));
        o_med=median(o_tr,'omitnan'); fr=mean(o_tr<10|isnan(o_tr))*100;
        fprintf('  %-11s : 線形平均 %6.2f / 中央値 %6.2f dB  失敗率 %3.0f%%  BER %.4f  |g0|中央 %.3f\n', ...
            ALGOS{ai}, o_lin, o_med, fr, mean(BERv(ai,idx_sd,:)), median(G0m(ai,idx_sd,:),'omitnan'));
    end
    fprintf('\n');
end

%% ==== 星座図（3手法横並び, 式5の y をそのまま表示）====
qpsk=[1+1i,1-1i,-1+1i,-1-1i];
figure('Name','サブアレイ→マルチチャネルDFE / 比例型LMS比較','Position',[80 80 330*nA 340*Nsd]);
for idx_sd=1:Nsd
    for ai=1:nA
        o_lin=10*log10(mean(P_sig(ai,idx_sd,:))/mean(P_err(ai,idx_sd,:)));
        vv=syms_show{ai,idx_sd}; if isempty(vv)||~any(isfinite(vv)), vv=zeros(4,1); end
        subplot(Nsd,nA,(idx_sd-1)*nA+ai);
        plot(real(vv),imag(vv),'.','Color',[0.1 0.6 0.9],'MarkerSize',3); hold on;
        plot(real(qpsk),imag(qpsk),'r+','MarkerSize',12,'LineWidth',2); axis equal; grid on;
        lim=safelim(vv); xlim([-lim lim]); ylim([-lim lim]);
        title(sprintf('%s 音源%d\nOSNR=%.1fdB',ALGOS{ai},idx_sd,o_lin));
    end
end
sgtitle(sprintf('サブアレイ→マルチチャネルDFE / NLMS vs IPNLMS vs BL21IPNLMS（μ=%.2f γ=%.3f K=%d）',mu_a,gamma_reg,Kblk),'FontWeight','bold');

%% ================= ローカル関数 =================
function out = mc_prop_dfe(X, symbols, Nf, Nb, Kblk, mu_a, mu_b, beta, gamma, useblk, Ntrain, mu_pll, delta)
% マルチチャネル スパース比例型LMS-DFE（Kida2026 式4-6 に忠実）
%   各ビーム個別FF a_i(Nf) + 個別PLL θ_i + 共有FB b(Nb)
%   d_til = Σ_i a_i^T q_i + b^T d_hat,  q_i = ff_i·exp(-jθ_i)
    [N,K]=size(X);
    A=zeros(Nf,K); for k=1:K, A(1,k)=1/K; end     % FF初期化（現在タップ）
    b=zeros(Nb,1); FF=zeros(Nf,K); theta=zeros(1,K); dhat=zeros(Nb,1);
    out=zeros(N,1);
    edges=round(linspace(0,Nb,Kblk+1));            % FBブロック境界
    for n=1:N
        FF=[X(n,:); FF(1:end-1,:)];                % 各ビームのタップ更新
        Q=FF.*exp(-1i*theta);                      % 位相補償 q_i (Nf×K)
        yv=sum(A.*Q,1);                            % y_i = a_i^T q_i (1×K)
        dtil=sum(yv)+b.'*dhat;  out(n)=dtil;
        d=sign(real(dtil))+1i*sign(imag(dtil));
        if n<=Ntrain, dref=symbols(n); else, dref=d; end
        e=dref-dtil;

        %% FF更新（各ビーム, 式5上段）
        for k=1:K
            a=A(:,k); q=Q(:,k);
            g=(1-beta)/(2*Nf)+(1+beta)*abs(a)/(2*sum(abs(a))+delta);   % 比例ゲイン(式4)
            Gqc=g.*conj(q); nrm=real(q'*(g.*q))+delta;                 % G q*, q^H G q
            upd=e*Gqc/nrm;                                            % データ項
            if gamma>0
                f=a/(norm(a)+delta);                                  % L2劣勾配(式6, FF平滑)
                proj=g.*f - Gqc*(sum(q.*g.*f)/nrm);                   % (G - Gq*q^TG/q^HGq) f
                upd=upd - gamma*proj;
            end
            A(:,k)=a+mu_a*upd;
        end

        %% FB更新（共有, 式5下段, L2,1ブロックスパース）
        g=(1-beta)/(2*Nb)+(1+beta)*abs(b)/(2*sum(abs(b))+delta);
        Gdc=g.*conj(dhat); nrmb=real(dhat'*(g.*dhat))+delta;
        updb=e*Gdc/nrmb;
        if gamma>0 && useblk
            gsub=zeros(Nb,1);
            for kk=1:Kblk
                ii=edges(kk)+1:edges(kk+1); if isempty(ii), continue; end
                gsub(ii)=b(ii)/(norm(b(ii))+delta);                   % ブロックL2,1劣勾配(式6)
            end
            projb=g.*gsub - Gdc*(sum(dhat.*g.*gsub)/nrmb);
            updb=updb - gamma*projb;
        end
        b=b+mu_b*updb;

        %% 各ビーム個別PLL
        theta=theta+mu_pll*imag(yv.*conj(dref));
        dhat=[d; dhat(1:end-1)];
    end
end

function [psig, perr, ber, g0] = eval_eq5(symbols, y, idx)
% Kida2017 式(5) に忠実: d_hat = y そのまま（内積スケーリングなし）
    s=symbols(idx); yy=y(idx);
    psig=sum(abs(s).^2); perr=sum(abs(s-yy).^2);
    ber =mean([real(yy)>0,imag(yy)>0]~=[real(s)>0,imag(s)>0],'all');
    g0  =(s'*yy)/(s'*s);                      % 参考: |g0|の1からのズレ診断
end

function L = safelim(v)
    a = abs([real(v(:)); imag(v(:))]); a = a(isfinite(a));
    if isempty(a), L = 3; else, L = max(3, ceil(max(a))); end
end

function h = build_cir_frac(amp, cs, Lh, L)
    h=zeros(Lh,1);
    for p=1:numel(amp)
        c=cs(p); m=(floor(c)-L:floor(c)+L).';
        ok=m>=0 & m<=Lh-1; m=m(ok); if isempty(m), continue; end
        x=m-c; w=0.5*(1+cos(pi*x/(L+1)));
        h(m+1)=h(m+1)+amp(p)*(sinc(x).*w);
    end
end

function y = fftconv(a, b)
    n=length(a)+length(b)-1; y=ifft(fft(a(:),n).*fft(b(:),n));
end

function sym = find_sample(sig, start, Sps, numSymbols, symbols, maxoff, Ntr)
% タイミング微調整は【トレーニング区間のみ】でスコアリング
    bestd=0; best=-inf;
    for d=0:Sps:maxoff
        o=start+d; idx=o+(0:numSymbols-1)*Sps;
        if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr));
        if v>best, best=v; bestd=d; end
    end
    sym=[]; best=-inf;
    for d=bestd-Sps:bestd+Sps
        o=start+d; idx=o+(0:numSymbols-1)*Sps;
        if idx(1)<1||idx(end)>length(sig), continue; end
        cand=sig(idx); v=osnr_of(cand(1:Ntr),symbols(1:Ntr));
        if v>best, best=v; sym=cand; end
    end
end

function v = osnr_of(cand, symbols)
% 焦点探索の採点用（タイミング選択のみ）
    g0=(symbols'*cand)/(symbols'*symbols);
    if abs(g0)<eps, v=-inf; return; end
    cc=cand/g0; v=sum(abs(symbols).^2)/max(sum(abs(symbols-cc).^2),eps);
end
