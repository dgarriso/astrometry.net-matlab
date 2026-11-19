function saturation = dcrawSaturation(make, model)
% dcrawSaturation  dcraw 9.28's table saturation level for a camera.
%
%   saturation = dcrawSaturation(make, model) returns the "maximum" of
%   the first entry of dcraw's adobe_coeff table whose name is a prefix
%   of "<make> <model>", or 0 if that entry has none (or no entry
%   matches). readCameraRaw then uses LibRaw's white level instead.
%
%   Input Arguments
%     make, model - Camera make and model, as rawinfo reports them
%       string scalar
%
%   Porting Notes
%     The table is data from adobe_coeff (dcraw.c revision 1.478, dcraw
%     9.28, "free for all uses"), written by tools/dcrawSaturationTable.py:
%     the 146 of its 571 entries that can decide a lookup.
%
%   See also readCameraRaw, rawinfo.

table = [
    "Canon EOS D6000", 0
    "Canon EOS D60", 4000
    "Canon EOS 5DS", 15510
    "Canon EOS 5D Mark IV", 0
    "Canon EOS 5D Mark III", 15488
    "Canon EOS 5D Mark II", 15600
    "Canon EOS 5D", 3692
    "Canon EOS 6D Mark II", 0
    "Canon EOS 6D", 15490
    "Canon EOS 7D Mark II", 13584
    "Canon EOS 7D", 13584
    "Canon EOS 10D", 4000
    "Canon EOS 20Da", 0
    "Canon EOS 20D", 4095
    "Canon EOS 40D", 16224
    "Canon EOS 50D", 15763
    "Canon EOS 60D", 12279
    "Canon EOS 70D", 15303
    "Canon EOS 100D", 13583
    "Canon EOS 300D", 4000
    "Canon EOS 350D", 4095
    "Canon EOS 400D", 3726
    "Canon EOS 450D", 14605
    "Canon EOS 500D", 13433
    "Canon EOS 550D", 15831
    "Canon EOS 600D", 13584
    "Canon EOS 650D", 13645
    "Canon EOS 700D", 15360
    "Canon EOS 750D", 13966
    "Canon EOS 760D", 13583
    "Canon EOS 1000D", 3651
    "Canon EOS 1100D", 13584
    "Canon EOS 1200D", 14274
    "Canon EOS 1300D", 13584
    "Canon EOS-1Ds Mark III", 15280
    "Canon EOS-1Ds Mark II", 3712
    "Canon EOS-1D Mark IV", 15280
    "Canon EOS-1D Mark III", 15280
    "Canon EOS-1D Mark II N", 3712
    "Canon EOS-1D Mark II", 3712
    "Canon EOS-1DS", 3616
    "Canon EOS-1D C", 15438
    "Canon EOS-1D X Mark II", 0
    "Canon EOS-1D X", 15438
    "Canon EOS-1D", 3616
    "Casio EX-Z10", 4095
    "Contax N Digital", 3870
    "Fujifilm F77", 4073
    "Fujifilm S20Pro", 0
    "Fujifilm S20", 16383
    "Fujifilm S2Pro", 3861
    "Fujifilm S3Pro", 15871
    "Fujifilm HS10 HS11", 3944
    "Fujifilm HS2", 4079
    "Kodak P850", 3964
    "Kodak P880", 4095
    "Kodak EasyShare Z990", 4077
    "Kodak EASYSHARE Z1015", 3825
    "Minolta DiMAGE 5", 3965
    "Minolta DiMAGE 7Hi", 3965
    "Minolta DiMAGE 7", 3965
    "Minolta DiMAGE A1", 3979
    "Minolta DiMAGE A200", 0
    "Minolta DiMAGE A2", 3983
    "Minolta DYNAX 5", 4091
    "Minolta DYNAX 7", 4091
    "Nikon D200", 4028
    "Nikon D3200", 4025
    "Nikon D5000", 3840
    "Nikon D5100", 15846
    "Nikon D600", 15879
    "Nikon D90", 3840
    "Nikon E700", 989
    "Nikon E800", 989
    "Nikon E950", 989
    "Olympus E-10", 4092
    "Olympus E-20", 4092
    "Olympus E-300", 0
    "Olympus E-330", 0
    "Olympus E-30", 4028
    "Olympus E-3", 3993
    "Olympus E-410", 3946
    "Olympus E-420", 4055
    "Olympus E-450", 4050
    "Olympus E-500", 0
    "Olympus E-510", 3946
    "Olympus E-520", 4050
    "Olympus E-5", 3820
    "Olympus E-600", 4015
    "Olympus E-620", 4015
    "Olympus E-P1", 4093
    "Olympus E-P2", 4093
    "Olympus E-PL2", 3315
    "Olympus E-PL5", 4043
    "Olympus E-M5MarkII", 0
    "Olympus E-M5", 4065
    "Olympus SP500UZ", 4095
    "Olympus SP510UZ", 4094
    "Olympus SP550UZ", 4094
    "Olympus SP560UZ", 4089
    "Pentax 645D", 15872
    "Panasonic DMC-FZ8", 3967
    "Panasonic DMC-FZ28", 3990
    "Panasonic DMC-FZ300", 0
    "Panasonic DMC-FZ30", 3988
    "Panasonic DMC-L10", 3990
    "Panasonic DMC-L1", 3967
    "Leica DIGILUX 3", 3967
    "Panasonic DMC-LX100", 0
    "Panasonic DMC-LX1", 3967
    "Leica D-LUX2", 3967
    "Panasonic DMC-FZ1000", 0
    "Panasonic DMC-FZ100", 4095
    "Leica V-LUX 2", 4095
    "Panasonic DMC-FZ150", 4095
    "Leica V-LUX 3", 4095
    "Panasonic DMC-FZ200", 4095
    "Leica V-LUX 4", 4095
    "Panasonic DMC-FX150", 4095
    "Panasonic DMC-G10", 0
    "Panasonic DMC-G1", 3988
    "Panasonic DMC-G2", 3900
    "Panasonic DMC-G3", 4095
    "Panasonic DMC-G5", 4095
    "Panasonic DMC-G6", 4095
    "Panasonic DMC-G7", 4095
    "Panasonic DMC-G8", 4095
    "Panasonic DC-G9", 4095
    "Panasonic DMC-GF1", 3986
    "Panasonic DMC-GF2", 4095
    "Panasonic DMC-GF3", 4095
    "Panasonic DMC-GF5", 4095
    "Panasonic DMC-GH1", 3986
    "Panasonic DMC-GH2", 3989
    "Red One", 65535
    "Samsung EX1", 15872
    "Samsung EX2F", 2047
    "Samsung NX2000", 0
    "Samsung NX2", 4095
    "Samsung WB2000", 4095
    "Sony DSLR-A100", 4075
    "Sony DSLR-A350", 4092
    "Sony DSLR-A450", 4075
    "Sony DSLR-A580", 4075
    "Sony DSLR-A500", 4075
    "Sony DSLR-A5", 4075
    ];
name = make + " " + model;
saturation = 0;
for k = 1:size(table, 1)
    if startsWith(name, table(k, 1))
        saturation = str2double(table(k, 2));
        return
    end
end
end
