% Crosstide: how much a second transmitter hurts a wireless link, on the same
% channel and on the next one. Runs in MATLAB or GNU Octave, no toolboxes.
1;

function h = rrc(beta, sps, span)
  % Root raised cosine pulse with unit energy.
  t = (-span*sps : span*sps)' / sps;
  h = zeros(size(t));
  for k = 1:numel(t)
    x = t(k);
    if x == 0
      h(k) = 1 - beta + 4*beta/pi;
    elseif abs(abs(4*beta*x) - 1) < 1e-9
      h(k) = beta/sqrt(2) * ((1+2/pi)*sin(pi/(4*beta)) + (1-2/pi)*cos(pi/(4*beta)));
    else
      h(k) = (sin(pi*x*(1-beta)) + 4*beta*x*cos(pi*x*(1+beta))) / (pi*x*(1-(4*beta*x)^2));
    end
  end
  h = h / norm(h);
end

function points = constellation(name)
  switch name
    case 'BPSK',  points = [-1; 1];
    case 'QPSK',  points = [1+1j; 1-1j; -1+1j; -1-1j];
    case '16QAM', [i, q] = meshgrid([-3 -1 1 3]); points = i(:) + 1j*q(:);
  end
  points = points / sqrt(mean(abs(points).^2));   % average power 1, whatever the scheme
end

function s = shape(symbols, h, sps)
  up = zeros(numel(symbols)*sps, 1);
  up(1:sps:end) = symbols;
  s = conv(up, h);
end

function out = receive(symbols, points, other, h, sps, sir, snr, spacing)
  % Add interference SIR dB below the signal, add noise, filter, sample.
  tx = shape(symbols, h, sps);
  n = (0:numel(tx)-1)';
  jam = shape(other, h, sps) .* exp(2j*pi*spacing*n/sps) * 10^(-sir/20);
  noise = 10^(-snr/20) * (randn(size(tx)) + 1j*randn(size(tx))) / sqrt(2);
  out.air = tx + jam + noise;
  y = conv(out.air, h);
  out.y = y(numel(h) + (0:numel(symbols)-1)*sps);
  [~, guess] = min(abs(out.y - points.'), [], 2);
  out.errors = mean(abs(points(guess) - symbols) > 1e-9);
end

function saveChart(f, name)
  set(f, 'color', 'w');
  print(f, [name '.png'], '-dpng', '-r130');
end

rand('seed', 7); randn('seed', 7);
count = 20000;  sps = 8;  h = rrc(0.25, sps, 8);
schemes = {'BPSK', 'QPSK', '16QAM'};
snr = 20;  spacing = 1.5;          % channels are 1.5 symbol rates apart
sirs = 0:2:24;
rate = zeros(numel(sirs), 3, 2);

for m = 1:3
  points = constellation(schemes{m});
  symbols = points(randi(numel(points), count, 1));
  qpsk = constellation('QPSK');
  other = qpsk(randi(4, count, 1));
  alone = receive(symbols, points, other, h, sps, Inf, snr, 0);
  for k = 1:numel(sirs)
    same = receive(symbols, points, other, h, sps, sirs(k), snr, 0);
    next = receive(symbols, points, other, h, sps, sirs(k), snr, spacing);
    rate(k, m, :) = [same.errors, next.errors];
  end

  fprintf('%-6s wrong symbols: no interference %.3f%%\n', schemes{m}, 100*alone.errors);
end
disp('Signal-to-interference (dB), then % wrong on the same channel for BPSK, QPSK, 16QAM, then on the next channel');
disp([sirs', 100*rate(:,:,1), 100*rate(:,:,2)]);

% Received points for QPSK with interference 8 dB weaker than the signal
points = constellation('QPSK');
symbols = points(randi(4, count, 1));  other = points(randi(4, count, 1));
same = receive(symbols, points, other, h, sps, 8, snr, 0);
next = receive(symbols, points, other, h, sps, 8, snr, spacing);
f = figure('visible', 'off', 'position', [0 0 1000 480]);
both = {same, next};  names = {'Same channel', 'Next channel'};
for k = 1:2
  subplot(1, 2, k);
  plot(real(both{k}.y(1:3000)), imag(both{k}.y(1:3000)), '.', 'color', [0.05 0.45 0.56], 'markersize', 5);
  axis([-2 2 -2 2]); axis square; grid on;
  title(names{k}); xlabel('In phase'); ylabel('Quadrature');
end
saveChart(f, 'constellations');

f = figure('visible', 'off', 'position', [0 0 1000 480]);
for k = 1:2
  x = both{k}.air;  nfft = 1024;  psd = zeros(nfft, 1);  blocks = floor(numel(x)/nfft);
  w = 0.5 - 0.5*cos(2*pi*(0:nfft-1)'/nfft);
  for b = 1:blocks
    psd = psd + abs(fft(w .* x((b-1)*nfft + (1:nfft)))).^2;
  end
  psd = 10*log10(fftshift(psd) / max(psd));
  subplot(1, 2, k);
  plot(((0:nfft-1) - nfft/2) / nfft * sps, psd, 'color', [0.05 0.45 0.56], 'linewidth', 1.2);
  axis([-3 3 -50 3]); grid on;
  title(names{k}); xlabel('Frequency (symbol rates)'); ylabel('Power (dB)');
end
saveChart(f, 'spectra');

% Self-check: on a clean link the matched filter must return every symbol exactly.
clean = receive(symbols, points, other, h, sps, Inf, 200, 0);
assert(max(abs(clean.y - symbols)) < 0.02);
