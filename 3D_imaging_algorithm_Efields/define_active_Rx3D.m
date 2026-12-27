function active_Rx= define_active_Rx3D(n_ant, n_v, filename)
% Run this code first before runing the Test_algorithms_3D, if use_active_Rx= true;
% writes the text file of the active receivers of each transmitter, read by
% get_rec_coord in Test_algorithms_3D.m when use_active_Rx= true.

if nargin < 1 || isempty(n_ant), n_ant= 12; end
if nargin < 2 || isempty(n_v), n_v= 5; end
n_src= n_ant*n_v;
if nargin < 3 || isempty(filename), filename= sprintf('active_Rx_nsrc%d.txt', n_src); end

%% selection: option 1, using a mathematical rule to remove the unwanted neighbors
h_min= 3;              % a receiver fewer than h_min antennas away around the ring ...
v_min= 2;              % ... and fewer than v_min rings above or below is removed
h_shift= zeros(1,n_v); % position of each ring's first antenna, in antenna spacings (0: all rings start alike)
reciprocity= true;     % true: only receivers j > i, so every pair is listed once (false lists both directions; the second is dropped)
show_pairs= true;      % show the n_src x n_src matrix of the active pairs

a= 1:n_src;
v= ceil(a/n_ant);                       % ring of each antenna
h= a - (v-1)*n_ant + h_shift(v);        % position around its ring
active_Rx= cell(n_src,1);
for i= 1:n_src
    dh= mod(h - h(i), n_ant);
    dh= min(dh, n_ant - dh);            % how many antennas apart around the ring
    dv= abs(v - v(i));                  % how many rings apart
    keep= ~(dh < h_min & dv < v_min) & a ~= i;
    if reciprocity
        keep= keep & a > i;
    end
    active_Rx{i}= a(keep);
end

%% selection: option 2,manually assign the active recivers for each transmitter

% active_Rx{1}= [4 5 6 7 8 9 10];       % or set any transmitter by hand
%% __________________________________________________________________________________________

fid= fopen(filename, 'w');
fprintf(fid, '%% active receivers of each transmitter: row i = Tx i, n_src = %d (%d rings of %d)\n', n_src, n_v, n_ant);
for i= 1:n_src
    fprintf(fid, '%s\n', strtrim(sprintf('%d ', active_Rx{i})));
end
fclose(fid);
fprintf('%s written: %d transmitters, %d source-receiver pairs\n', filename, n_src, sum(cellfun(@numel, active_Rx)));

if show_pairs
    P= false(n_src);
    for i= 1:n_src
        P(i, active_Rx{i})= true;
    end
    figure; imagesc(P), axis square, colormap(gray)
    xlabel('receiver'), ylabel('transmitter'), title(sprintf('active pairs (white): %d', nnz(P)))
end
end