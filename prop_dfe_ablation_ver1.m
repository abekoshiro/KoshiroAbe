%% ============================================================
%  prop_dfe_ablation_ver1.m
%  マルチチャネル スパース比例型LMS-DFE の【不安定要因の切り分け】。
%  β・γ・タップ数を「一度に1つだけ」変えて、各要因の純粋な効果を見る。
%
%  肝: 試行ごとにサブアレイPTRビーム X を1回だけ作り、
%      全パラメータ設定を【同じ X】で等化し直す。
%      → 試行間の乱数ばらつきが相殺され、β/γ/タップ数の効果だけが残る。
%
%  3つの掃引（各掃引は1因子のみ変化, 他は基準値固定）:
%    ① β掃引   : γ=0, Nf=Nb=基準    → βの安定性への効果
%    ② γ掃引   : β=-0.2, Nf=Nb=基準  → 正則化の効果（β固定）
%    ③ タップ掃引: β=-0.2, γ=0        → 収束/安定への効果
%
%  アルゴリズムは Sub_Multi_DFE_simulator_ver1 と同一（Kida2026 式4-6）。
%  OSNRは Kida2017 式5 準拠。依存: read_arrivals_asc.m, rrc_time_domain.m
% ============================================================
arr_file = 'JamTank_Arr_ver3.arr';    % ★使用中のARRに合わせる
[Arr, Pos] = read_arrivals_asc(arr_file);
Nrr=size(Arr,1); Nrz=size(Arr,2); Nsd=size(Arr,3); NUM_RX=Nrr*Nrz;
fprintf('ARR: %dch, 音源%d\n', NUM_RX, Nsd);

%% ==== 信号 ====
Rs=5000; Sps=16; Fs=Rs*Sps; numSymbols=2000;
alpha=0.25; Ncycle=max(20,ceil(4.5/alpha)); SNR_dB=20; Lfrac=16;

%% ==== 基準パラメータ（掃引しない因子はこれで固定）====
K_SUB   = min(8, NUM_RX);     % ★サブアレイ数（必要なら4等に変更）
Nf0=20; Nb0=20; Kblk=10;      % 基準タップ長・FBブロック数
mu=0.2; mu_pll=0.01; Ntrain=600; delta=1e-3;
Ntrials = 20;                 % 失敗率の分解能のため多めに
beta0 = -0.2;                 % 基準β（IPNLMSの安定点）

ch_sub = min(K_SUB, ceil((1:NUM_RX)'/ceil(NUM_RX/K_SUB)))';
ch_rr=zeros(NUM_RX,1); ch_rz=zeros(NUM_RX,1); cc=0;
for irr=1:Nrr, for irz=1:Nrz, cc=cc+1; ch_rr(cc)=irr; ch_rz(cc)=irz; end, end

%% ==== 掃引設定（group, label, beta, gamma, useblk, Nf, Nb, xval）====
cfg = {};
% ① β掃引（γ=0, Nf=Nb=基準）
for b = [-1.0 -0.6 -0.2 0.0 0.2 0.4]
    cfg{end+1} = struct('g','beta','lab',sprintf('β=%+.2f',b),'beta',b,'gamma',0,'ublk',false,'Nf',Nf0,'Nb',Nb0,'x',b);
end
% ② γ掃引（β=基準, FBブロック正則化ON, Nf=Nb=基準）
for gm = [0 0.005 0.01 0.025 0.05]
    cfg{end+1} = struct('g','gamma','lab',sprintf('γ=%.3f',gm),'beta',beta0,'gamma',gm,'ublk',true,'Nf',Nf0,'Nb',Nb0,'x',gm);
end
% ③ タップ掃引（β=基準, γ=0）
for L = [10 15 20 30]
    cfg{end+1} = struct('g','tap','lab',sprintf('Nf=Nb=%d',L),'beta',beta0,'gamma',0,'ublk',false,'Nf',L,'Nb',L,'x',L);
end
Ncfg=numel(cfg);

%% ==== RRC ====
rrc=rrc_time_domain(Rs,Ncycle,alpha,Fs); bad=~isfinite(rrc);
if any(bad), val=alpha/sqrt(2)*((1+2/pi)*sin(pi/(4*alpha))+(1-2/pi)*cos(pi/(4*alpha))); rrc(bad)=val; end
rrc=rrc(:)/sqrt(sum(abs(rrc).^2)); gd=Ncycle*Sps;

OSdb=nan(Ncfg,Ntrials); BERv=nan(Ncfg,Ntrials);   % 各設定×試行

idx_sd=1;   % 代表音源（必要ならループ化）
gmin=inf; Lmax=0;
for ch=1:NUM_RX
    d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0);
    if ~isempty(d), gmin=min(gmin,min(d)); end
end
for ch=1:NUM_RX
    d=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay); d=d(d>0)-gmin; d=d(d>=0);
    if ~isempty(d), Lmax=max(Lmax,round(max(d)*Fs)+1); end
end
Lh=Lmax+2*Lfrac+4;

fprintf('切り分け: %d設定 × %d試行（同一ビームで等化し直し, K_SUB=%d, μ=%.2f）\n\n',Ncfg,Ntrials,K_SUB,mu);

for it=1:Ntrials
    %% 送信・チャネル・PTR → ビーム X（1試行につき1回だけ構築）
    bits=randi([0 1],2*numSymbols,1);
    symbols=(2*bits(1:2:end)-1)+1i*(2*bits(2:2:end)-1);
    up=zeros(numSymbols*Sps,1); up(1:Sps:end)=symbols; tx=conv(up,rrc); Ltx=length(tx);
    plen=Ltx+3*Lh+4*length(rrc);
    sub_ptr=zeros(plen,K_SUB); sub_ac=zeros(plen,K_SUB);
    for ch=1:NUM_RX
        amp=Arr(ch_rr(ch),ch_rz(ch),idx_sd).A; dl=real(Arr(ch_rr(ch),ch_rz(ch),idx_sd).delay);
        v=(dl>0); amp=amp(v); dl=dl(v); dl=dl-gmin; v=(dl>=0); amp=amp(v); dl=dl(v);
        if isempty(dl), continue; end
        h=build_cir_frac(amp,dl*Fs+Lfrac,Lh,Lfrac);
        rxBase=fftconv(tx,h); sp=mean(abs(rxBase).^2); np=sp/10^(SNR_dB/10);
        rxn=rxBase+sqrt(np/2)*(randn(size(rxBase))+1i*randn(size(rxBase)));
        rxmf=fftconv(rxn,rrc); g=conj(flipud(h));
        z=fftconv(rxmf,g); hac=fftconv(h,g);
        Lz=min(length(z),plen); La=min(length(hac),plen); si=ch_sub(ch);
        sub_ptr(1:Lz,si)=sub_ptr(1:Lz,si)+z(1:Lz); sub_ac(1:La,si)=sub_ac(1:La,si)+hac(1:La);
    end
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
    X=X(:,valid); Kv=size(X,2); ti=(Ntrain+1):numSymbols;
    if Kv==0, continue; end

    %% 同じ X を全設定で等化し直す
    for c=1:Ncfg
        q=cfg{c};
        y=mc_prop_dfe(X,symbols,q.Nf,q.Nb,Kblk,mu,mu,q.beta,q.gamma,q.ublk,Ntrain,mu_pll,delta);
        if all(isfinite(y))
            s=symbols(ti); yy=y(ti);
            OSdb(c,it)=10*log10(sum(abs(s).^2)/sum(abs(s-yy).^2));
            BERv(c,it)=mean([real(yy)>0,imag(yy)>0]~=[real(s)>0,imag(s)>0],'all');
        else
            OSdb(c,it)=-30; BERv(c,it)=0.5;
        end
    end
end

%% ==== 出力（掃引ごとに表）====
report=@(sel,hdr) print_group(cfg,OSdb,BERv,sel,hdr);
report(strcmp(cellfun(@(c)c.g,cfg,'uni',0),'beta'),  sprintf('① β掃引  （γ=0, Nf=Nb=%d）  ← βの安定性への効果',Nf0));
report(strcmp(cellfun(@(c)c.g,cfg,'uni',0),'gamma'), sprintf('② γ掃引  （β=%.1f, FBブロック, Nf=Nb=%d）  ← 正則化の効果',beta0,Nf0));
report(strcmp(cellfun(@(c)c.g,cfg,'uni',0),'tap'),   sprintf('③ タップ掃引（β=%.1f, γ=0）  ← 収束/安定への効果',beta0));

%% ==== 図（3掃引を横並び: 中央値OSNRと失敗率）====
groups={'beta','gamma','tap'}; gtitle={'① β','② γ','③ タップ長'};
figure('Name','不安定要因の切り分け','Position',[80 80 1200 380]);
for gi=1:3
    sel=find(strcmp(cellfun(@(c)c.g,cfg,'uni',0),groups{gi}));
    xv=cellfun(@(c)c.x,cfg(sel)); [xv,ord]=sort(xv); sel=sel(ord);
    med=arrayfun(@(c)median(OSdb(c,:),'omitnan'),sel);
    fr =arrayfun(@(c)mean(OSdb(c,:)<10|isnan(OSdb(c,:)))*100,sel);
    subplot(1,3,gi); yyaxis left;
    plot(xv,med,'-o','LineWidth',1.8); ylabel('中央値OSNR [dB]'); ylim([0 20]);
    yyaxis right; bar(xv,fr,0.4,'FaceAlpha',0.3); ylabel('失敗率 [%]'); ylim([0 100]);
    grid on; title(gtitle{gi});
    if gi==1, xlabel('β'); elseif gi==2, xlabel('γ'); else, xlabel('Nf=Nb'); end
end
sgtitle(sprintf('スパース比例型LMS-DFE 不安定要因の切り分け（K_{SUB}=%d, μ=%.2f, %d試行, 同一ビーム）',K_SUB,mu,Ntrials),'FontWeight','bold');

%% ================= ローカル関数 =================
function print_group(cfg,OSdb,BERv,sel,hdr)
    idx=find(sel);
    fprintf('==================================================================\n');
    fprintf(' %s\n',hdr);
    fprintf('==================================================================\n');
    for c=idx
        o=OSdb(c,:); b=BERv(c,:);
        fprintf('  %-12s : 中央値 %6.2f dB  線形平均 %6.2f dB  失敗率 %3.0f%%  BER %.4f\n', ...
            cfg{c}.lab, median(o,'omitnan'), ...
            10*log10(mean(10.^(o/10),'omitnan')), ...   % 参考: dB平均ではなく線形平均相当
            mean(o<10|isnan(o))*100, mean(b,'omitnan'));
    end
    fprintf('\n');
end

function out = mc_prop_dfe(X, symbols, Nf, Nb, Kblk, mu_a, mu_b, beta, gamma, useblk, Ntrain, mu_pll, delta)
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
