function bits = qpsk_gray_demod(s)
%QPSK_GRAY_DEMOD  qpsk_gray_mod の逆（硬判定）。Communications Toolbox 不要。
%  受信処理でBER/ビット復元に使う。等化・位相補正後のシンボルを渡すこと。
%
%  入力 s    : QPSKシンボル（複素数。符号で判定するので振幅は任意）。M×N 可。
%  出力 bits : 2ビット/シンボルを列方向に積んだ 0/1 配列（M×N → 2M×N）。
%
%  マッピングは qpsk_gray_mod と一致:
%    b0 = imag(s)<0 ,  b1 = real(s)<0
%  （π/4回転QPSK: 第1象限=00, 第2象限=01, 第3象限=11, 第4象限=10）

    b0 = double(imag(s) < 0);
    b1 = double(real(s) < 0);
    [M, N] = size(s);
    bits = zeros(2*M, N);
    bits(1:2:end, :) = b0;
    bits(2:2:end, :) = b1;
end
