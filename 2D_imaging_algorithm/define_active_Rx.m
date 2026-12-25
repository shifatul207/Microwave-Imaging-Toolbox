function active_Rx= define_active_Rx(n_src, filename)
% Run this code first before runing the Test_algorithms_2D, if use_active_Rx= true;
% writes the text file of the active receivers of each transmitter, read by
% get_rec_coord in Test_algorithms_2D.m when use_active_Rx= true.
%   Edit the selection below, then run it, e.g.  define_active_Rx(12)
%   Row i of the file lists the receivers (antenna indices) that are active for transmitter i,
%   e.g. "4 5 6 7 8 9 10"; an empty row means transmitter i is not used. Lines starting with %
%   are comments. The file can also be edited by hand.
%   The 2D datasets store one value per pair i < j (reciprocity): a pair (j,i) is read from
%   (i,j), and if both (i,j) and (j,i) are active, get_rec_coord uses only the first listed.

if nargin < 1 || isempty(n_src), n_src= 12; end
if nargin < 2 || isempty(filename), filename= sprintf('active_Rx_nsrc%d.txt', n_src); end

%% selection: option 1, using a mathematical rule to remove the unwanted neighbors
d_min= 3;              % active receivers are at least d_min antennas away around the ring
reciprocity= true;     % true: only receivers j > i, so every pair is listed once (false lists both directions; the second is dropped)
show_pairs= true;      % show the n_src x n_src matrix of the active pairs

active_Rx= cell(n_src,1);
for i= 1:n_src
    j= 1:n_src;
    d= min(abs(j-i), n_src-abs(j-i));     % how many antennas apart around the ring
    keep= d >= d_min;
    if reciprocity
        keep= keep & j > i;
    end
    active_Rx{i}= j(keep);
end

%% selection: option 2,manually assign the active recivers for each transmitter

% active_Rx{1}= [4 5 6 7 8 9 10];       % or set any transmitter by hand
%% __________________________________________________________________________________________

fid= fopen(filename, 'w');
fprintf(fid, '%% active receivers of each transmitter: row i = Tx i, n_src = %d\n', n_src);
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