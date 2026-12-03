function crop = dcrawCanonCrop(rawWidth, rawHeight)
% dcrawCanonCrop  dcraw 9.28's crop for a Canon raw image of a given size.
%
%   crop = dcrawCanonCrop(rawWidth, rawHeight) returns dcraw's margins for
%   a Canon raw image whose full sensor (rawinfo's CFAImageSize) is
%   rawWidth x rawHeight, or [] if dcraw's table has no entry for that
%   size. crop is a struct with fields
%     left, top       margins (pixels skipped at the left and top)
%     width, height   the image dcraw keeps
%     filters         dcraw's CFA pattern for this size (8 bits, repeated
%                     in each byte of dcraw's filters), or 0 to keep the
%                     file's
%   As in dcraw, the last entry of that size wins.
%
%   Input Arguments
%     rawWidth, rawHeight - Full raw image size
%       positive integer scalar
%
%   Porting Notes
%     The table is canon[][11] of identify() (dcraw.c revision 1.478,
%     dcraw 9.28, "free for all uses"): raw width, raw height, left and
%     top margins, right and bottom reductions, four masked-area values
%     (black levels come from LibRaw, so unused) and the filters byte.
%     Written by tools/dcrawTables.py. dcraw's override for unique_id
%     0x2720000 (left 8, top 16) is not reproduced.
%
%   See also readCameraRaw, dcrawAdobeCoeff.

table = [
     1944  1416     0     0    48     0     0     0     0     0     0
     2144  1560     4     8    52     2     0     0     0    25     0
     2224  1456    48     6     0     2     0     0     0     0     0
     2376  1728    12     6    52     2     0     0     0     0     0
     2672  1968    12     6    44     2     0     0     0     0     0
     3152  2068    64    12     0     0    16     0     0     0     0
     3160  2344    44    12     4     4     0     0     0     0     0
     3344  2484     4     6    52     6     0     0     0     0     0
     3516  2328    42    14     0     0     0     0     0     0     0
     3596  2360    74    12     0     0     0     0     0     0     0
     3744  2784    52    12     8    12     0     0     0     0     0
     3944  2622    30    18     6     2     0     0     0     0     0
     3948  2622    42    18     0     2     0     0     0     0     0
     3984  2622    76    20     0     2    14     0     0     0     0
     4104  3048    48    12    24    12     0     0     0     0     0
     4116  2178     4     2     0     0     0     0     0     0     0
     4152  2772   192    12     0     0     0     0     0     0     0
     4160  3124   104    11     8    65     0     0     0     0     0
     4176  3062    96    17     8     0     0    16     0     7    73
     4192  3062    96    17    24     0     0    16     0     0    73
     4312  2876    22    18     0     2     0     0     0     0     0
     4352  2874    62    18     0     0     0     0     0     0     0
     4476  2954    90    34     0     0     0     0     0     0     0
     4480  3348    12    10    36    12     0     0     0    18    73
     4480  3366    80    50     0     0     0     0     0     0     0
     4496  3366    80    50    12     0     0     0     0     0     0
     4768  3516    96    16     0     0     0    16     0     0     0
     4832  3204    62    26     0     0     0     0     0     0     0
     4832  3228    62    51     0     0     0     0     0     0     0
     5108  3349    98    13     0     0     0     0     0     0     0
     5120  3318   142    45    62     0     0     0     0     0     0
     5280  3528    72    52     0     0     0     0     0     0     0
     5344  3516   142    51     0     0     0     0     0     0     0
     5344  3584   126   100     0     2     0     0     0     0     0
     5360  3516   158    51     0     0     0     0     0     0     0
     5568  3708    72    38     0     0     0     0     0     0     0
     5632  3710    96    17     0     0     0    16     0     0    73
     5712  3774    62    20    10     2     0     0     0     0     0
     5792  3804   158    51     0     0     0     0     0     0     0
     5920  3950   122    80     2     0     0     0     0     0     0
     6096  4051    76    35     0     0     0     0     0     0     0
     6096  4056    72    34     0     0     0     0     0     0     0
     6288  4056   264    36     0     0     0     0     0     0     0
     6384  4224   120    44     0     0     0     0     0     0     0
     6880  4544   136    42     0     0     0     0     0     0     0
     8896  5920   160    64     0     0     0     0     0     0     0
    ];
crop = [];
for k = 1:size(table, 1)
    if table(k, 1) == rawWidth && table(k, 2) == rawHeight
        crop = struct("left", table(k, 3), "top", table(k, 4), ...
            "width", rawWidth - table(k, 3) - table(k, 5), ...
            "height", rawHeight - table(k, 4) - table(k, 6), "filters", table(k, 11));
    end
end
end
