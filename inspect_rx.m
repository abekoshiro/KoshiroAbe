%% ============================================================
%  inspect_rx.m
%  実験の受信データ(.mat)を解析する前に「中身を見る」点検スクリプト。
%   ・録音の構造（ch数・長さ・サンプリング）
%   ・1chの波形とスペクトル（周波数帯が想定どおりか）
%   ・プローブchirp整合フィルタ → フレーム先頭の検出＋マルチパス(実CIR)の様子
%
%  まずこれで「プローブとデータがどこにあるか」「遅延広がりはどの程度か」を把握し、
%  その後に本処理（DDC→同期→等化→BER）を組む。
%  Toolbox不要（chirp/spectrogramは使わず自前生成・FFTで代替）。
% ============================================================
matfile  = 'received.mat';     % ★受信ファイル名に変更
data_var = 'cut_data';         % 受信データ変数名
fs_var   = 'fs';               % サンプリング変数名
ch_show  = 1;                  % 可視化するチャネル

%% 送信フレームのパラメータ（送信生成時と同じ値に）
Fc=18e3; BW=8e3; Alpha=0.25;   % 搬送波・シンボルレート・ロールオフ
tc=0.05;                       % プローブchirp長 [s]
f0=Fc-BW*(1+Alpha/2); f1=Fc+BW*(1+Alpha/2);   % chirp掃引帯域（既定）

%% ==== 読込 ====
S=load(matfile);
x=S.(data_var); fs=S.(fs_var);
if size(x,2)>size(x,1), x=x.'; end            % [サンプル×ch] に正規化
[N,M]=size(x);
fprintf('録音: %d サンプル × %d ch | fs=%.0f Hz | 長さ=%.2f s\n', N, M, fs, N/fs);
if isfield(S,'ch_num'), fprintf('ch_num=%g\n', S.ch_num); end
if isfield(S,'rx_time'), disp(S.rx_time); end
ch=double(x(:,ch_show));
ch=ch-mean(ch);                                % DC除去

%% ==== 波形 ＋ スペクトル ====
t=(0:N-1).'/fs;
figure('Name','受信波形・スペクトル','Position',[80 80 980 640]);
subplot(3,1,1); plot(t,ch); grid on; xlabel('時間 [s]'); ylabel('振幅');
title(sprintf('受信 ch%d 波形（全%.1fs）',ch_show,N/fs));

% スペクトル（全体のFFT, 片側）
Nf=2^nextpow2(N); Xf=fft(ch,Nf); f=(0:Nf/2-1)*fs/Nf;
subplot(3,1,2); plot(f/1e3, 20*log10(abs(Xf(1:Nf/2))+eps)); grid on;
xlim([0 min(50,fs/2e3)]); xlabel('周波数 [kHz]'); ylabel('振幅 [dB]');
title('振幅スペクトル（13-23kHz にQPSK, 9-27kHzにchirpの掃引が見えるはず）');
hold on; yl=ylim; plot([Fc Fc]/1e3,yl,'r--'); text(Fc/1e3,yl(2),' Fc','Color','r');

% 簡易スペクトログラム（自前STFT, Toolbox不要）
win=2048; hop=round(win/2); nseg=floor((N-win)/hop);
nseg=min(nseg,1500);                           % 表示上限
Sxx=zeros(win/2,nseg); w=hann(win);
for k=1:nseg
    seg=ch((k-1)*hop+(1:win)).*w; F=fft(seg); Sxx(:,k)=abs(F(1:win/2));
end
subplot(3,1,3);
imagesc(((0:nseg-1)*hop+win/2)/fs, (0:win/2-1)*fs/win/1e3, 20*log10(Sxx+eps));
set(gca,'YDir','normal'); ylim([0 min(50,fs/2e3)]); colorbar;
xlabel('時間 [s]'); ylabel('周波数 [kHz]'); title('スペクトログラム（chirp掃引→データ帯が見える）');

%% ==== プローブchirp 整合フィルタ（同期＋実CIR）====
tax=((1:round(tc*fs))/fs).';
probe=cos(2*pi*(f0*tax + (f1-f0)/(2*tc)*tax.^2));   % 送信と同じchirp（パスバンド）
mf=flipud(probe);                                   % 整合フィルタ（実信号なので反転のみ）
Lc=N+length(mf)-1; Lp=2^nextpow2(Lc);
corr=ifft(fft(ch,Lp).*fft(mf,Lp)); corr=corr(1:Lc);
[pkv,pk]=max(abs(corr));
fprintf('プローブ検出: %.4f s（サンプル %d, |相関|=%.3g）\n', pk/fs, pk, pkv);

figure('Name','プローブ整合（同期＋CIR）','Position',[120 120 980 420]);
subplot(1,2,1); plot((0:Lc-1)/fs, abs(corr)); grid on;
xlabel('時間 [s]'); ylabel('|整合出力|'); title('プローブ整合フィルタ出力（全体）');
subplot(1,2,2);
w0=pk-round(1e-3*fs); w1=pk+round(10e-3*fs); w0=max(1,w0); w1=min(Lc,w1);
plot(((w0:w1)-pk)/fs*1e3, abs(corr(w0:w1))); grid on;
xlabel('遅延 [ms]（最大ピーク=0）'); ylabel('|整合出力|');
title('ピーク周辺拡大＝実チャネルのマルチパス(CIR)');

fprintf('\n次の確認:\n');
fprintf(' ・スペクトル/スペクトログラムで 13-23kHz帯 と chirp掃引が見えるか\n');
fprintf(' ・プローブ整合の拡大図で「遅延広がり(ms)」がどの程度か → 等化器設計に直結\n');
fprintf(' ・録音15sに送信3sが何回入っているか（繰り返し送信か1回か）\n');
