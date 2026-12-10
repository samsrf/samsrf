function BilatGii(B, L, R)
%
% BilatGii(B, L, R)
%
% Saves a bilateral GII file by combining the left hemisphere GII called L 
% & the right hemisphere GII called R in the file B. You only need to
% provide the names for L, R, and B - the GII extension is added automatically.
%
% 08/12/2026 - Written (DSS)

L = gifti([L '.gii']); % Left hemisphere GII
R = gifti([R '.gii']); % Right hemisphere GII
G = L;
G.cdata = [L.cdata; R.cdata]; % Combine data
save(G, [B '.gii']); % Save bilateral GII