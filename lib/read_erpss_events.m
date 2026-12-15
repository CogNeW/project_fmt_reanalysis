function [events, n_samples] = read_erpss_events(rdf_path)
%READ_ERPSS_EVENTS  Event codes from an ERPSS .rdf file, skipping the EEG samples.
%   [events, n_samples] = read_erpss_events(rdf_path)
%   events    : table with columns sample (1-based) and code, sorted by sample
%   n_samples : length of the recording, in samples
%
%   Port of Ed Vogel's erpss_events.py, itself based on read_erpss.m (Duann &
%   Delorme, EEGLAB). The file is a sequence of blocks. For a block whose tag
%   0x00F0AA55 starts at byte p:
%     p + 6    uint16  number of channels
%     p + 10   uint16  samples per channel in this block
%     p + 20   uint16  number of events
%     p + 22   uint16  block size if compressed
%     p + 72   one 4-byte record per event:
%              uint8 sample offset, uint8 condition code, uint16 event code
%     p + 512  int16 EEG samples, channels x samples
%   An event's sample = offset + (block number - 1) * samples per block + 1.

BLOCK_TAG = uint32(hex2dec('00F0AA55'));
HEADER_BYTES = 512;
EVENT_RECORDS_OFFSET = 72;

file_id = fopen(rdf_path, 'r', 'ieee-le');
assert(file_id > 0, 'Cannot open %s', rdf_path);
close_file = onCleanup(@() fclose(file_id));

fseek(file_id, 0, 'eof');
file_bytes = ftell(file_id);
fseek(file_id, 0, 'bof');
file_header = fread(file_id, 3, 'uint16=>double');
is_compressed = file_header(3) ~= 0;

block_start = find_block_tag(file_id, 0, file_bytes, BLOCK_TAG);
assert(~isempty(block_start), 'No ERPSS block found in %s', rdf_path);

[event_samples, event_codes] = deal({});
n_blocks = 0;
samples_per_block = NaN;
while block_start + HEADER_BYTES <= file_bytes
    fseek(file_id, block_start, 'bof');
    if fread(file_id, 1, 'uint32=>uint32') ~= BLOCK_TAG
        % Out of step with the block layout: resynchronise on the next tag.
        block_start = find_block_tag(file_id, block_start + 4, file_bytes, BLOCK_TAG);
        if isempty(block_start)
            break
        end
        continue
    end

    fseek(file_id, block_start, 'bof');
    block_header = fread(file_id, 12, 'uint16=>double');
    n_channels         = block_header(4);
    samples_per_block  = block_header(6);
    n_events           = block_header(11);
    compressed_size    = block_header(12);
    n_blocks = n_blocks + 1;

    if n_events > 0
        fseek(file_id, block_start + EVENT_RECORDS_OFFSET, 'bof');
        records = fread(file_id, 4 * n_events, 'uint8=>uint8');
        as_uint16 = typecast(records, 'uint16');
        sample_offsets = double(records(1:4:end));
        event_samples{end+1} = sample_offsets + (n_blocks - 1) * samples_per_block + 1; %#ok<AGROW>
        event_codes{end+1}   = double(as_uint16(2:2:end));                              %#ok<AGROW>
    end

    if is_compressed
        data_bytes = 2 * compressed_size;
    else
        data_bytes = 2 * n_channels * samples_per_block;
    end
    block_start = block_start + HEADER_BYTES + data_bytes;
end

events = table(vertcat(event_samples{:}), vertcat(event_codes{:}), ...
               'VariableNames', {'sample', 'code'});
events = sortrows(events, 'sample');     % sortrows is stable
n_samples = n_blocks * samples_per_block;
end


function tag_start = find_block_tag(file_id, search_from, file_bytes, BLOCK_TAG)
% Byte offset of the first 4-byte-aligned block tag at or after search_from,
% or [] if there is none.
CHUNK_BYTES = 2^22;
search_from = ceil(search_from / 4) * 4;
tag_start = [];
while search_from < file_bytes
    fseek(file_id, search_from, 'bof');
    words = fread(file_id, CHUNK_BYTES / 4, 'uint32=>uint32');
    hit = find(words == BLOCK_TAG, 1);
    if ~isempty(hit)
        tag_start = search_from + (hit - 1) * 4;
        return
    end
    search_from = search_from + CHUNK_BYTES;
end
end
