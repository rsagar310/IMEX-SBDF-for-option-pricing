function w = jump_integral(p, v)

v(1) = v(1)/2;
v(end) = v(end)/2;
w = real(ifft(p.ghat.*fft(v, p.nfft)));
w = p.lambda*p.dx*w(p.M+2:2*p.M);

end
