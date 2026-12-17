% Independent MATLAB verification.
% (1) Direct eigendecomposition of the leaf coronas of the 2-sample collision
%     G = 5 K_{1,33} + K_{1,273},  H = 4 K_{1,105} + 20 K_1  (444 vertices each),
%     with no use of the energy formula.
% (2) Exact symbolic check (Symbolic Math Toolbox) of every square array and of the
%     k-sample collision identities, including the 4-sample one from the (6,4) array.

function verify_matlab()
fprintf('--- (1) direct diagonalisation of G o K_r-bar, H o K_r-bar ---\n');
cache = containers.Map('KeyType','char','ValueType','double');
for r = [4 64 5]
    EG = 5*starCoronaE(33, r, cache) + starCoronaE(273, r, cache);
    EH = 4*starCoronaE(105, r, cache) + 20*starCoronaE(0, r, cache);
    fprintf('r = %3d   E(G o K_r) = %.10f   E(H o K_r) = %.10f   diff = %+.3e\n', r, EG, EH, EG - EH);
end

fprintf('--- (2) exact symbolic checks ---\n');
arrays = { ...
  {'k=2 small', sym([0 33 105 273]), sym([4 16]).^2}, ...
  {'k=3', sym([0 1845 9405 31680 131040]), sym([2 54 306]).^2}, ...
  {'(5,4) Levinstein #1', sym([216 567 1128 1848 5496]).^2, sym([0 1198800 2695680 22269520])}, ...
  {'(6,4) Levinstein', sym([2988 4356 5787 11164 17046 23948]).^2, sym([0 16594560 137675520 1202947200])} };
for i = 1:numel(arrays)
    a = arrays{i}{2}; b = arrays{i}{3};
    S = a.' + b;                                   % all sums
    ok = all(isAlways(sqrt(S) == floor(sqrt(S)), 'Unknown', 'false'), 'all');
    fprintf('%-22s %dx%d  all sums perfect squares: %d\n', arrays{i}{1}, numel(a), numel(b), ok);
end
% 4-sample collision identity: sum_j w_j (sqrt(m_j + t^2) - t) = 0 for the four t's
M = sym([10046592 24561225 115706752 281637972 564578560]);
w = sym([40998573 -38799264 15325992 -7643020 1653309]);
T = sym([2988 5052 12108 34812]);
for t = T
    s = sum(w .* (sqrt(M + t^2) - t));
    fprintf('4-sample identity at r = t^2/4 = %s :  %s\n', char(t^2/4), char(simplify(s)));
end
s1 = sum(w .* (sqrt(M + 4) - 2));                 % r = 1, off-sample
fprintf('off-sample r = 1 : %s\n', char(vpa(s1, 12)));
end

function E = starCoronaE(m, r, cache)
% energy of K_{1,m} o K_r-bar by building the adjacency matrix and calling eig
key = sprintf('%d_%d', m, r);
if isKey(cache, key), E = cache(key); return; end
n = m + 1;                      % star: vertex 1 is the centre (m = 0 gives K_1)
A = zeros(n);
A(1, 2:n) = 1; A(2:n, 1) = 1;
N = n * (r + 1);
B = zeros(N);
B(1:n, 1:n) = A;
for i = 1:n
    idx = n + (i-1)*r + (1:r);
    B(i, idx) = 1; B(idx, i) = 1;
end
E = sum(abs(eig(B)));
cache(key) = E;
end
