% MATLAB checks of the newest data:
% (1) the three primitive (5,4) arrays beyond max X <= 40000 (Symbolic Math Toolbox, exact);
% (2) the 11-vertex one-sample collision K_{3,4}+2K_2 vs K_{2,8}+K_1, by building the
%     decorated graphs and calling eig, and by exact symbolic simplification;
% (3) the three primitive (6,4) arrays found with t <= 200000 (exact);
% (4) the 8-vertex one-sample collision, two diamonds joined by two edges versus K_{3,4}
%     with a perfect matching on its four-vertex side plus K_1, in the same two ways as (2).
function verify_matlab_new()
X = {sym([18 6192 8048 35837 48528]), sym([720 4440 7320 10380 42372]), sym([1320 2904 7755 13560 48840])};
D = {sym([35069760 151437312 374886720]), sym([21760000 96602625 245846016]), sym([12911184 70848000 356224000])};
for i = 1:3
    S = (X{i}.^2).' + [sym(0) D{i}];
    ok = all(isAlways(sqrt(S) == floor(sqrt(S)), 'Unknown', 'false'), 'all');
    fprintf('new (5,4) #%d: all 20 sums perfect squares: %d, gcd = %s\n', i, ok, char(gcd([X{i}.^2 D{i}])));
end
G = blkdiag(kbip(3,4), kbip(1,1), kbip(1,1));     % K_{3,4} + 2 K_2   (11 vertices)
H = blkdiag(kbip(2,8), 0);                         % K_{2,8} + K_1     (11 vertices)
for r = 1:3
    fprintf('r = %d:  E(G o K_r) = %.12f   E(H o K_r) = %.12f   diff = %+.2e\n', r, ...
        sum(abs(eig(leaf(G,r)))), sum(abs(eig(leaf(H,r)))), sum(abs(eig(leaf(G,r)))) - sum(abs(eig(leaf(H,r)))));
end
sG = [12 12 1 1 1 1 0 0 0 0 0]; sH = [16 16 0 0 0 0 0 0 0 0 0];
d = simplify(sum(sqrt(sym(sG) + 4)) - sum(sqrt(sym(sH) + 4)));
fprintf('exact symbolic difference at r = 1: %s   (value of each side: %s)\n', char(d), char(simplify(sum(sqrt(sym(sH)+4)))));

X6 = {sym([6587 22715 56645 133595 199205 272915]), sym([6720 15855 26880 45440 69510 129290]), ...
      sym([47898 60390 113498 197190 381402 508410])};
D6 = {sym([670142375 9814718375 35568830375]), sym([1396410624 4138344000 19532448000]), ...
      sym([3642792300 18579385125 36981093996])};
for i = 1:3
    S = (X6{i}.^2).' + [sym(0) D6{i}];
    ok = all(isAlways(sqrt(S) == floor(sqrt(S)), 'Unknown', 'false'), 'all');
    fprintf('new (6,4) #%d: all 24 sums perfect squares: %d, gcd = %s\n', i, ok, char(gcd([X6{i}.^2 D6{i}])));
end

G8 = edges2adj(8, [1 4; 2 5; 3 5; 2 6; 3 6; 5 6; 1 7; 2 7; 4 7; 1 8; 3 8; 4 8]);
H8 = edges2adj(8, [1 5; 2 5; 3 5; 1 6; 2 6; 3 6; 1 7; 2 7; 3 7; 5 7; 1 8; 2 8; 3 8; 6 8]);
fprintf('8-vertex pair, eigenvalues of G: %s\n', mat2str(sort(eig(G8))', 6));
fprintf('8-vertex pair, eigenvalues of H: %s\n', mat2str(sort(eig(H8))', 6));
for r = 1:3
    eG = sum(abs(eig(leaf(G8,r)))); eH = sum(abs(eig(leaf(H8,r))));
    fprintf('r = %d:  E(G o K_r) = %.12f   E(H o K_r) = %.12f   diff = %+.2e\n', r, eG, eH, eG - eH);
end
x = sym('x');
pG = charpoly(sym(G8), x); pH = charpoly(sym(H8), x);
fprintf('characteristic polynomials: G %s,  H %s\n', char(factor(pG)), char(factor(pH)));
sG8 = [9 5 5 1 1 1 1 1]; sH8 = [16 9 1 1 1 0 0 0];   % squared spectra read off the factorisations
okG = isAlways(expand(charpoly(sym(G8)^2, x) - prod(x - sym(sG8))) == 0);
okH = isAlways(expand(charpoly(sym(H8)^2, x) - prod(x - sym(sH8))) == 0);
fprintf('squared spectra are the eigenvalues of A^2: G %d, H %d\n', okG, okH);
d8 = simplify(sum(sqrt(sym(sG8) + 4)) - sum(sqrt(sym(sH8) + 4)));
fprintf('exact symbolic difference at r = 1: %s   (value of each side: %s)\n', char(d8), char(simplify(sum(sqrt(sym(sH8)+4)))));
end
function A = edges2adj(n, E)
A = zeros(n);
for k = 1:size(E,1), A(E(k,1),E(k,2)) = 1; A(E(k,2),E(k,1)) = 1; end
end
function A = kbip(p, q)
A = [zeros(p) ones(p,q); ones(q,p) zeros(q)];
end
function B = leaf(A, r)
n = size(A,1); B = zeros(n*(r+1)); B(1:n,1:n) = A;
for i = 1:n, idx = n + (i-1)*r + (1:r); B(i,idx) = 1; B(idx,i) = 1; end
end
