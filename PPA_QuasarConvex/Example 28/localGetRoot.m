function tPos = localGetRoot(d, A, x0, c)
    coeffs = [d' * A * d, 2 * d' * A * (x0 - c), (x0 - c)' * A * (x0 - c) - 1];
    rts = roots(coeffs);
    rts = rts(imag(rts) == 0);      % 只取实根
    rts = rts(rts > 0);             % 只要正实根
    if isempty(rts)
        error('该方向无合适的正实根，请换方向');
    end
    tPos = min(rts);
end