function entry = dcrawAdobeCoeff(make, model)
% dcrawAdobeCoeff  dcraw 9.28's adobe_coeff table entry for a camera.
%
%   entry = dcrawAdobeCoeff(make, model) returns the first entry of
%   dcraw's adobe_coeff table whose name is a prefix of "<make> <model>",
%   as a struct with fields
%     found      true if an entry matched
%     black      the entry's black level (0: dcraw keeps its own)
%     maximum    the entry's saturation level (0: dcraw keeps its own)
%     hasMatrix  true if the entry has a color matrix; without one dcraw
%                leaves the colors raw (raw_color)
%
%   Input Arguments
%     make, model - Camera make and model, as rawinfo reports them
%       string scalar
%
%   Porting Notes
%     The table is data from adobe_coeff (dcraw.c revision 1.478, dcraw
%     9.28, "free for all uses"), all 571 entries in dcraw's order,
%     written by tools/dcrawTables.py. The color matrices themselves are
%     not needed: they equal LibRaw's (readCameraRaw uses rawinfo's).
%
%   See also readCameraRaw, dcrawCanonCrop.

table = [
    "AgfaPhoto DC-833m", 0, 0, 1
    "Apple QuickTake", 0, 0, 1
    "Canon EOS D2000", 0, 0, 1
    "Canon EOS D6000", 0, 0, 1
    "Canon EOS D30", 0, 0, 1
    "Canon EOS D60", 0, 4000, 1
    "Canon EOS 5DS", 0, 15510, 1
    "Canon EOS 5D Mark IV", 0, 0, 1
    "Canon EOS 5D Mark III", 0, 15488, 1
    "Canon EOS 5D Mark II", 0, 15600, 1
    "Canon EOS 5D", 0, 3692, 1
    "Canon EOS 6D Mark II", 0, 0, 1
    "Canon EOS 6D", 0, 15490, 1
    "Canon EOS 7D Mark II", 0, 13584, 1
    "Canon EOS 7D", 0, 13584, 1
    "Canon EOS 10D", 0, 4000, 1
    "Canon EOS 20Da", 0, 0, 1
    "Canon EOS 20D", 0, 4095, 1
    "Canon EOS 30D", 0, 0, 1
    "Canon EOS 40D", 0, 16224, 1
    "Canon EOS 50D", 0, 15763, 1
    "Canon EOS 60D", 0, 12279, 1
    "Canon EOS 70D", 0, 15303, 1
    "Canon EOS 77D", 0, 0, 1
    "Canon EOS 80D", 0, 0, 1
    "Canon EOS 100D", 0, 13583, 1
    "Canon EOS 200D", 0, 0, 1
    "Canon EOS 300D", 0, 4000, 1
    "Canon EOS 350D", 0, 4095, 1
    "Canon EOS 400D", 0, 3726, 1
    "Canon EOS 450D", 0, 14605, 1
    "Canon EOS 500D", 0, 13433, 1
    "Canon EOS 550D", 0, 15831, 1
    "Canon EOS 600D", 0, 13584, 1
    "Canon EOS 650D", 0, 13645, 1
    "Canon EOS 700D", 0, 15360, 1
    "Canon EOS 750D", 0, 13966, 1
    "Canon EOS 760D", 0, 13583, 1
    "Canon EOS 800D", 0, 0, 1
    "Canon EOS 1000D", 0, 3651, 1
    "Canon EOS 1100D", 0, 13584, 1
    "Canon EOS 1200D", 0, 14274, 1
    "Canon EOS 1300D", 0, 13584, 1
    "Canon EOS 1500D", 0, 0, 1
    "Canon EOS 3000D", 0, 0, 1
    "Canon EOS M6", 0, 0, 1
    "Canon EOS M5", 0, 0, 1
    "Canon EOS M3", 0, 0, 1
    "Canon EOS M100", 0, 0, 1
    "Canon EOS M10", 0, 0, 1
    "Canon EOS M", 0, 0, 1
    "Canon EOS-1Ds Mark III", 0, 15280, 1
    "Canon EOS-1Ds Mark II", 0, 3712, 1
    "Canon EOS-1D Mark IV", 0, 15280, 1
    "Canon EOS-1D Mark III", 0, 15280, 1
    "Canon EOS-1D Mark II N", 0, 3712, 1
    "Canon EOS-1D Mark II", 0, 3712, 1
    "Canon EOS-1DS", 0, 3616, 1
    "Canon EOS-1D C", 0, 15438, 1
    "Canon EOS-1D X Mark II", 0, 0, 1
    "Canon EOS-1D X", 0, 15438, 1
    "Canon EOS-1D", 0, 3616, 1
    "Canon EOS C500", 853, 0, 1
    "Canon PowerShot A530", 0, 0, 0
    "Canon PowerShot A50", 0, 0, 1
    "Canon PowerShot A5", 0, 0, 1
    "Canon PowerShot G10", 0, 0, 1
    "Canon PowerShot G11", 0, 0, 1
    "Canon PowerShot G12", 0, 0, 1
    "Canon PowerShot G15", 0, 0, 1
    "Canon PowerShot G16", 0, 0, 1
    "Canon PowerShot G1 X Mark III", 0, 0, 1
    "Canon PowerShot G1 X", 0, 0, 1
    "Canon PowerShot G1", 0, 0, 1
    "Canon PowerShot G2", 0, 0, 1
    "Canon PowerShot G3 X", 0, 0, 1
    "Canon PowerShot G3", 0, 0, 1
    "Canon PowerShot G5 X", 0, 0, 1
    "Canon PowerShot G5", 0, 0, 1
    "Canon PowerShot G6", 0, 0, 1
    "Canon PowerShot G7 X", 0, 0, 1
    "Canon PowerShot G9 X Mark II", 0, 0, 1
    "Canon PowerShot G9 X", 0, 0, 1
    "Canon PowerShot G9", 0, 0, 1
    "Canon PowerShot Pro1", 0, 0, 1
    "Canon PowerShot Pro70", 34, 0, 1
    "Canon PowerShot Pro90", 0, 0, 1
    "Canon PowerShot S30", 0, 0, 1
    "Canon PowerShot S40", 0, 0, 1
    "Canon PowerShot S45", 0, 0, 1
    "Canon PowerShot S50", 0, 0, 1
    "Canon PowerShot S60", 0, 0, 1
    "Canon PowerShot S70", 0, 0, 1
    "Canon PowerShot S90", 0, 0, 1
    "Canon PowerShot S95", 0, 0, 1
    "Canon PowerShot S100", 0, 0, 1
    "Canon PowerShot S110", 0, 0, 1
    "Canon PowerShot S120", 0, 0, 1
    "Canon PowerShot SX1 IS", 0, 0, 1
    "Canon PowerShot SX50 HS", 0, 0, 1
    "Canon PowerShot SX60 HS", 0, 0, 1
    "Canon PowerShot A3300", 0, 0, 1
    "Canon PowerShot A470", 0, 0, 1
    "Canon PowerShot A610", 0, 0, 1
    "Canon PowerShot A620", 0, 0, 1
    "Canon PowerShot A630", 0, 0, 1
    "Canon PowerShot A640", 0, 0, 1
    "Canon PowerShot A650", 0, 0, 1
    "Canon PowerShot A720", 0, 0, 1
    "Canon PowerShot S3 IS", 0, 0, 1
    "Canon PowerShot SX110 IS", 0, 0, 1
    "Canon PowerShot SX220", 0, 0, 1
    "Canon IXUS 160", 0, 0, 1
    "Casio EX-S20", 0, 0, 1
    "Casio EX-Z750", 0, 0, 1
    "Casio EX-Z10", 128, 4095, 1
    "CINE 650", 0, 0, 1
    "CINE 660", 0, 0, 1
    "CINE", 0, 0, 1
    "Contax N Digital", 0, 3870, 1
    "DXO ONE", 0, 0, 1
    "Epson R-D1", 0, 0, 1
    "Fujifilm E550", 0, 0, 1
    "Fujifilm E900", 0, 0, 1
    "Fujifilm F5", 0, 0, 1
    "Fujifilm F6", 0, 0, 1
    "Fujifilm F77", 0, 4073, 1
    "Fujifilm F7", 0, 0, 1
    "Fujifilm F8", 0, 0, 1
    "Fujifilm GFX 50S", 0, 0, 1
    "Fujifilm S100FS", 514, 0, 1
    "Fujifilm S1", 0, 0, 1
    "Fujifilm S20Pro", 0, 0, 1
    "Fujifilm S20", 512, 16383, 1
    "Fujifilm S2Pro", 128, 3861, 1
    "Fujifilm S3Pro", 0, 15871, 1
    "Fujifilm S5Pro", 0, 0, 1
    "Fujifilm S5000", 0, 0, 1
    "Fujifilm S5100", 0, 0, 1
    "Fujifilm S5500", 0, 0, 1
    "Fujifilm S5200", 0, 0, 1
    "Fujifilm S5600", 0, 0, 1
    "Fujifilm S6", 0, 0, 1
    "Fujifilm S7000", 0, 0, 1
    "Fujifilm S9000", 0, 0, 1
    "Fujifilm S9500", 0, 0, 1
    "Fujifilm S9100", 0, 0, 1
    "Fujifilm S9600", 0, 0, 1
    "Fujifilm SL1000", 0, 0, 1
    "Fujifilm IS-1", 0, 0, 1
    "Fujifilm IS Pro", 0, 0, 1
    "Fujifilm HS10 HS11", 0, 3944, 1
    "Fujifilm HS2", 0, 4079, 1
    "Fujifilm HS3", 0, 0, 1
    "Fujifilm HS50EXR", 0, 0, 1
    "Fujifilm F900EXR", 0, 0, 1
    "Fujifilm X100F", 0, 0, 1
    "Fujifilm X100S", 0, 0, 1
    "Fujifilm X100T", 0, 0, 1
    "Fujifilm X100", 0, 0, 1
    "Fujifilm X10", 0, 0, 1
    "Fujifilm X20", 0, 0, 1
    "Fujifilm X30", 0, 0, 1
    "Fujifilm X70", 0, 0, 1
    "Fujifilm X-Pro1", 0, 0, 1
    "Fujifilm X-Pro2", 0, 0, 1
    "Fujifilm X-A10", 0, 0, 1
    "Fujifilm X-A20", 0, 0, 1
    "Fujifilm X-A1", 0, 0, 1
    "Fujifilm X-A2", 0, 0, 1
    "Fujifilm X-A3", 0, 0, 1
    "Fujifilm X-A5", 0, 0, 1
    "Fujifilm X-E1", 0, 0, 1
    "Fujifilm X-E2S", 0, 0, 1
    "Fujifilm X-E2", 0, 0, 1
    "Fujifilm X-E3", 0, 0, 1
    "Fujifilm X-H1", 0, 0, 1
    "Fujifilm X-M1", 0, 0, 1
    "Fujifilm X-S1", 0, 0, 1
    "Fujifilm X-T1", 0, 0, 1
    "Fujifilm X-T2", 0, 0, 1
    "Fujifilm XF1", 0, 0, 1
    "Fujifilm XQ", 0, 0, 1
    "GoPro HERO5 Black", 0, 0, 1
    "Imacon Ixpress", 0, 0, 1
    "Kodak NC2000", 0, 0, 1
    "Kodak DCS315C", 8, 0, 1
    "Kodak DCS330C", 8, 0, 1
    "Kodak DCS420", 0, 0, 1
    "Kodak DCS460", 0, 0, 1
    "Kodak EOSDCS1", 0, 0, 1
    "Kodak EOSDCS3B", 0, 0, 1
    "Kodak DCS520C", 178, 0, 1
    "Kodak DCS560C", 177, 0, 1
    "Kodak DCS620C", 177, 0, 1
    "Kodak DCS620X", 176, 0, 1
    "Kodak DCS660C", 173, 0, 1
    "Kodak DCS720X", 0, 0, 1
    "Kodak DCS760C", 0, 0, 1
    "Kodak DCS Pro SLR", 0, 0, 1
    "Kodak DCS Pro 14nx", 0, 0, 1
    "Kodak DCS Pro 14", 0, 0, 1
    "Kodak ProBack645", 0, 0, 1
    "Kodak ProBack", 0, 0, 1
    "Kodak P712", 0, 0, 1
    "Kodak P850", 0, 3964, 1
    "Kodak P880", 0, 4095, 1
    "Kodak EasyShare Z980", 0, 0, 1
    "Kodak EasyShare Z981", 0, 0, 1
    "Kodak EasyShare Z990", 0, 4077, 1
    "Kodak EASYSHARE Z1015", 0, 3825, 1
    "Leaf CMost", 0, 0, 1
    "Leaf Valeo 6", 0, 0, 1
    "Leaf Aptus 54S", 0, 0, 1
    "Leaf Aptus 65", 0, 0, 1
    "Leaf Aptus 75", 0, 0, 1
    "Leaf", 0, 0, 1
    "Mamiya ZD", 0, 0, 1
    "Micron 2010", 110, 0, 1
    "Minolta DiMAGE 5", 0, 3965, 1
    "Minolta DiMAGE 7Hi", 0, 3965, 1
    "Minolta DiMAGE 7", 0, 3965, 1
    "Minolta DiMAGE A1", 0, 3979, 1
    "Minolta DiMAGE A200", 0, 0, 1
    "Minolta DiMAGE A2", 0, 3983, 1
    "Minolta DiMAGE Z2", 0, 0, 1
    "Minolta DYNAX 5", 0, 4091, 1
    "Minolta DYNAX 7", 0, 4091, 1
    "Motorola PIXL", 0, 0, 1
    "Nikon D100", 0, 0, 1
    "Nikon D1H", 0, 0, 1
    "Nikon D1X", 0, 0, 1
    "Nikon D1", 0, 0, 1
    "Nikon D200", 0, 4028, 1
    "Nikon D2H", 0, 0, 1
    "Nikon D2X", 0, 0, 1
    "Nikon D3000", 0, 0, 1
    "Nikon D3100", 0, 0, 1
    "Nikon D3200", 0, 4025, 1
    "Nikon D3300", 0, 0, 1
    "Nikon D3400", 0, 0, 1
    "Nikon D300", 0, 0, 1
    "Nikon D3X", 0, 0, 1
    "Nikon D3S", 0, 0, 1
    "Nikon D3", 0, 0, 1
    "Nikon D40X", 0, 0, 1
    "Nikon D40", 0, 0, 1
    "Nikon D4S", 0, 0, 1
    "Nikon D4", 0, 0, 1
    "Nikon Df", 0, 0, 1
    "Nikon D5000", 0, 3840, 1
    "Nikon D5100", 0, 15846, 1
    "Nikon D5200", 0, 0, 1
    "Nikon D5300", 0, 0, 1
    "Nikon D5500", 0, 0, 1
    "Nikon D5600", 0, 0, 1
    "Nikon D500", 0, 0, 1
    "Nikon D50", 0, 0, 1
    "Nikon D5", 0, 0, 1
    "Nikon D600", 0, 15879, 1
    "Nikon D610", 0, 0, 1
    "Nikon D60", 0, 0, 1
    "Nikon D7000", 0, 0, 1
    "Nikon D7100", 0, 0, 1
    "Nikon D7200", 0, 0, 1
    "Nikon D7500", 0, 0, 1
    "Nikon D750", 0, 0, 1
    "Nikon D700", 0, 0, 1
    "Nikon D70", 0, 0, 1
    "Nikon D850", 0, 0, 1
    "Nikon D810", 0, 0, 1
    "Nikon D800", 0, 0, 1
    "Nikon D80", 0, 0, 1
    "Nikon D90", 0, 3840, 1
    "Nikon E700", 0, 989, 1
    "Nikon E800", 0, 989, 1
    "Nikon E950", 0, 989, 1
    "Nikon E995", 0, 0, 1
    "Nikon E2100", 0, 0, 1
    "Nikon E2500", 0, 0, 1
    "Nikon E3200", 0, 0, 1
    "Nikon E4300", 0, 0, 1
    "Nikon E4500", 0, 0, 1
    "Nikon E5000", 0, 0, 1
    "Nikon E5400", 0, 0, 1
    "Nikon E5700", 0, 0, 1
    "Nikon E8400", 0, 0, 1
    "Nikon E8700", 0, 0, 1
    "Nikon E8800", 0, 0, 1
    "Nikon COOLPIX A", 0, 0, 1
    "Nikon COOLPIX B700", 200, 0, 1
    "Nikon COOLPIX P330", 200, 0, 1
    "Nikon COOLPIX P340", 200, 0, 1
    "Nikon COOLPIX P6000", 0, 0, 1
    "Nikon COOLPIX P7000", 0, 0, 1
    "Nikon COOLPIX P7100", 0, 0, 1
    "Nikon COOLPIX P7700", 200, 0, 1
    "Nikon COOLPIX P7800", 200, 0, 1
    "Nikon 1 V3", 0, 0, 1
    "Nikon 1 J4", 0, 0, 1
    "Nikon 1 J5", 0, 0, 1
    "Nikon 1 S2", 200, 0, 1
    "Nikon 1 V2", 0, 0, 1
    "Nikon 1 J3", 0, 0, 1
    "Nikon 1 AW1", 0, 0, 1
    "Nikon 1 ", 0, 0, 1
    "Olympus AIR A01", 0, 0, 1
    "Olympus C5050", 0, 0, 1
    "Olympus C5060", 0, 0, 1
    "Olympus C7070", 0, 0, 1
    "Olympus C70", 0, 0, 1
    "Olympus C80", 0, 0, 1
    "Olympus E-10", 0, 4092, 1
    "Olympus E-1", 0, 0, 1
    "Olympus E-20", 0, 4092, 1
    "Olympus E-300", 0, 0, 1
    "Olympus E-330", 0, 0, 1
    "Olympus E-30", 0, 4028, 1
    "Olympus E-3", 0, 3993, 1
    "Olympus E-400", 0, 0, 1
    "Olympus E-410", 0, 3946, 1
    "Olympus E-420", 0, 4055, 1
    "Olympus E-450", 0, 4050, 1
    "Olympus E-500", 0, 0, 1
    "Olympus E-510", 0, 3946, 1
    "Olympus E-520", 0, 4050, 1
    "Olympus E-5", 0, 3820, 1
    "Olympus E-600", 0, 4015, 1
    "Olympus E-620", 0, 4015, 1
    "Olympus E-P1", 0, 4093, 1
    "Olympus E-P2", 0, 4093, 1
    "Olympus E-P3", 0, 0, 1
    "Olympus E-P5", 0, 0, 1
    "Olympus E-PL1s", 0, 0, 1
    "Olympus E-PL1", 0, 0, 1
    "Olympus E-PL2", 0, 3315, 1
    "Olympus E-PL3", 0, 0, 1
    "Olympus E-PL5", 0, 4043, 1
    "Olympus E-PL6", 0, 0, 1
    "Olympus E-PL7", 0, 0, 1
    "Olympus E-PL8", 0, 0, 1
    "Olympus E-PL9", 0, 0, 1
    "Olympus E-PM1", 0, 0, 1
    "Olympus E-PM2", 0, 0, 1
    "Olympus E-M10", 0, 0, 1
    "Olympus E-M1Mark II", 0, 0, 1
    "Olympus E-M1", 0, 0, 1
    "Olympus E-M5MarkII", 0, 0, 1
    "Olympus E-M5", 0, 4065, 1
    "Olympus PEN-F", 0, 0, 1
    "Olympus SH-2", 0, 0, 1
    "Olympus SP350", 0, 0, 1
    "Olympus SP3", 0, 0, 1
    "Olympus SP500UZ", 0, 4095, 1
    "Olympus SP510UZ", 0, 4094, 1
    "Olympus SP550UZ", 0, 4094, 1
    "Olympus SP560UZ", 0, 4089, 1
    "Olympus SP570UZ", 0, 0, 1
    "Olympus STYLUS1", 0, 0, 1
    "Olympus TG-4", 0, 0, 1
    "Olympus TG-5", 0, 0, 1
    "Olympus XZ-10", 0, 0, 1
    "Olympus XZ-1", 0, 0, 1
    "Olympus XZ-2", 0, 0, 1
    "OmniVision", 0, 0, 1
    "Pentax *ist DL2", 0, 0, 1
    "Pentax *ist DL", 0, 0, 1
    "Pentax *ist DS2", 0, 0, 1
    "Pentax *ist DS", 0, 0, 1
    "Pentax *ist D", 0, 0, 1
    "Pentax K10D", 0, 0, 1
    "Pentax K1", 0, 0, 1
    "Pentax K20D", 0, 0, 1
    "Pentax K200D", 0, 0, 1
    "Pentax K2000", 0, 0, 1
    "Pentax K-m", 0, 0, 1
    "Pentax K-x", 0, 0, 1
    "Pentax K-r", 0, 0, 1
    "Pentax K-1", 0, 0, 1
    "Pentax K-30", 0, 0, 1
    "Pentax K-3 II", 0, 0, 1
    "Pentax K-3", 0, 0, 1
    "Pentax K-5 II", 0, 0, 1
    "Pentax K-5", 0, 0, 1
    "Pentax K-70", 0, 0, 1
    "Pentax K-7", 0, 0, 1
    "Pentax K-S1", 0, 0, 1
    "Pentax K-S2", 0, 0, 1
    "Pentax KP", 0, 0, 1
    "Pentax Q-S1", 0, 0, 1
    "Pentax 645D", 0, 15872, 1
    "Panasonic DMC-CM1", 15, 0, 1
    "Panasonic DC-FZ80", 0, 0, 1
    "Panasonic DMC-FZ8", 0, 3967, 1
    "Panasonic DMC-FZ18", 0, 0, 1
    "Panasonic DMC-FZ28", 15, 3990, 1
    "Panasonic DMC-FZ2500", 15, 0, 1
    "Panasonic DMC-FZ330", 15, 0, 1
    "Panasonic DMC-FZ300", 15, 0, 1
    "Panasonic DMC-FZ30", 0, 3988, 1
    "Panasonic DMC-FZ3", 15, 0, 1
    "Panasonic DMC-FZ4", 15, 0, 1
    "Panasonic DMC-FZ50", 0, 0, 1
    "Panasonic DMC-FZ7", 15, 0, 1
    "Leica V-LUX1", 0, 0, 1
    "Panasonic DMC-L10", 15, 3990, 1
    "Panasonic DMC-L1", 0, 3967, 1
    "Leica DIGILUX 3", 0, 3967, 1
    "Panasonic DMC-LC1", 0, 0, 1
    "Leica DIGILUX 2", 0, 0, 1
    "Panasonic DMC-LX100", 15, 0, 1
    "Leica D-LUX (Typ 109)", 15, 0, 1
    "Panasonic DMC-LF1", 15, 0, 1
    "Leica C (Typ 112)", 15, 0, 1
    "Panasonic DMC-LX1", 0, 3967, 1
    "Leica D-LUX2", 0, 3967, 1
    "Panasonic DMC-LX2", 0, 0, 1
    "Leica D-LUX3", 0, 0, 1
    "Panasonic DMC-LX3", 15, 0, 1
    "Leica D-LUX 4", 15, 0, 1
    "Panasonic DMC-LX5", 15, 0, 1
    "Leica D-LUX 5", 15, 0, 1
    "Panasonic DMC-LX7", 15, 0, 1
    "Leica D-LUX 6", 15, 0, 1
    "Panasonic DMC-LX9", 15, 0, 1
    "Panasonic DMC-FZ1000", 15, 0, 1
    "Leica V-LUX (Typ 114)", 15, 0, 1
    "Panasonic DMC-FZ100", 15, 4095, 1
    "Leica V-LUX 2", 15, 4095, 1
    "Panasonic DMC-FZ150", 15, 4095, 1
    "Leica V-LUX 3", 15, 4095, 1
    "Panasonic DMC-FZ200", 15, 4095, 1
    "Leica V-LUX 4", 15, 4095, 1
    "Panasonic DMC-FX150", 15, 4095, 1
    "Panasonic DMC-G10", 0, 0, 1
    "Panasonic DMC-G1", 15, 3988, 1
    "Panasonic DMC-G2", 15, 3900, 1
    "Panasonic DMC-G3", 15, 4095, 1
    "Panasonic DMC-G5", 15, 4095, 1
    "Panasonic DMC-G6", 15, 4095, 1
    "Panasonic DMC-G7", 15, 4095, 1
    "Panasonic DMC-G8", 15, 4095, 1
    "Panasonic DC-G9", 15, 4095, 1
    "Panasonic DMC-GF1", 15, 3986, 1
    "Panasonic DMC-GF2", 15, 4095, 1
    "Panasonic DMC-GF3", 15, 4095, 1
    "Panasonic DMC-GF5", 15, 4095, 1
    "Panasonic DMC-GF6", 15, 0, 1
    "Panasonic DMC-GF7", 15, 0, 1
    "Panasonic DMC-GF8", 15, 0, 1
    "Panasonic DC-GF9", 15, 0, 1
    "Panasonic DMC-GH1", 15, 3986, 1
    "Panasonic DMC-GH2", 15, 3989, 1
    "Panasonic DMC-GH3", 15, 0, 1
    "Panasonic DMC-GH4", 15, 0, 1
    "Panasonic DC-GH5S", 15, 0, 1
    "Panasonic DC-GH5", 15, 0, 1
    "Panasonic DMC-GM1", 15, 0, 1
    "Panasonic DMC-GM5", 15, 0, 1
    "Panasonic DMC-GX1", 15, 0, 1
    "Panasonic DMC-GX7", 15, 0, 1
    "Panasonic DMC-GX85", 15, 0, 1
    "Panasonic DMC-GX8", 15, 0, 1
    "Panasonic DC-GX9", 15, 0, 1
    "Panasonic DMC-ZS100", 15, 0, 1
    "Panasonic DC-ZS200", 15, 0, 1
    "Panasonic DMC-ZS40", 15, 0, 1
    "Panasonic DMC-ZS50", 15, 0, 1
    "Panasonic DMC-TZ82", 15, 0, 1
    "Panasonic DMC-ZS6", 15, 0, 1
    "Panasonic DMC-ZS70", 15, 0, 1
    "Leica S (Typ 007)", 0, 0, 1
    "Leica X", 0, 0, 1
    "Leica Q (Typ 116)", 0, 0, 1
    "Leica M (Typ 262)", 0, 0, 1
    "Leica SL (Typ 601)", 0, 0, 1
    "Leica TL2", 0, 0, 1
    "Leica TL", 0, 0, 1
    "Leica CL", 0, 0, 1
    "Leica M10", 0, 0, 1
    "Phase One H 20", 0, 0, 1
    "Phase One H 25", 0, 0, 1
    "Phase One P 2", 0, 0, 1
    "Phase One P 30", 0, 0, 1
    "Phase One P 45", 0, 0, 1
    "Phase One P40", 0, 0, 1
    "Phase One P65", 0, 0, 1
    "Photron BC2-HD", 0, 0, 1
    "Red One", 704, 65535, 1
    "Ricoh GR II", 0, 0, 1
    "Ricoh GR", 0, 0, 1
    "Samsung EX1", 0, 15872, 1
    "Samsung EX2F", 0, 2047, 1
    "Samsung EK-GN120", 0, 0, 1
    "Samsung NX mini", 0, 0, 1
    "Samsung NX3300", 0, 0, 1
    "Samsung NX3000", 0, 0, 1
    "Samsung NX30", 0, 0, 1
    "Samsung NX2000", 0, 0, 1
    "Samsung NX2", 0, 4095, 1
    "Samsung NX1000", 0, 0, 1
    "Samsung NX1100", 0, 0, 1
    "Samsung NX11", 0, 0, 1
    "Samsung NX10", 0, 0, 1
    "Samsung NX500", 0, 0, 1
    "Samsung NX5", 0, 0, 1
    "Samsung NX1", 0, 0, 1
    "Samsung WB2000", 0, 4095, 1
    "Samsung GX-1", 0, 0, 1
    "Samsung GX20", 0, 0, 1
    "Samsung S85", 0, 0, 1
    "Sinar", 0, 0, 1
    "Sony DSC-F828", 0, 0, 1
    "Sony DSC-R1", 0, 0, 1
    "Sony DSC-V3", 0, 0, 1
    "Sony DSC-RX100M", 0, 0, 1
    "Sony DSC-RX100", 0, 0, 1
    "Sony DSC-RX10M4", 0, 0, 1
    "Sony DSC-RX10", 0, 0, 1
    "Sony DSC-RX1RM2", 0, 0, 1
    "Sony DSC-RX1", 0, 0, 1
    "Sony DSC-RX0", 200, 0, 1
    "Sony DSLR-A100", 0, 4075, 1
    "Sony DSLR-A290", 0, 0, 1
    "Sony DSLR-A2", 0, 0, 1
    "Sony DSLR-A300", 0, 0, 1
    "Sony DSLR-A330", 0, 0, 1
    "Sony DSLR-A350", 0, 4092, 1
    "Sony DSLR-A380", 0, 0, 1
    "Sony DSLR-A390", 0, 0, 1
    "Sony DSLR-A450", 0, 4075, 1
    "Sony DSLR-A580", 0, 4075, 1
    "Sony DSLR-A500", 0, 4075, 1
    "Sony DSLR-A5", 0, 4075, 1
    "Sony DSLR-A700", 0, 0, 1
    "Sony DSLR-A850", 0, 0, 1
    "Sony DSLR-A900", 0, 0, 1
    "Sony ILCA-68", 0, 0, 1
    "Sony ILCA-77M2", 0, 0, 1
    "Sony ILCA-99M2", 0, 0, 1
    "Sony ILCE-6", 0, 0, 1
    "Sony ILCE-7M2", 0, 0, 1
    "Sony ILCE-7M3", 0, 0, 1
    "Sony ILCE-7S", 0, 0, 1
    "Sony ILCE-7RM3", 0, 0, 1
    "Sony ILCE-7RM2", 0, 0, 1
    "Sony ILCE-7R", 0, 0, 1
    "Sony ILCE-7", 0, 0, 1
    "Sony ILCE-9", 0, 0, 1
    "Sony ILCE", 0, 0, 1
    "Sony NEX-5N", 0, 0, 1
    "Sony NEX-5R", 0, 0, 1
    "Sony NEX-5T", 0, 0, 1
    "Sony NEX-3N", 0, 0, 1
    "Sony NEX-3", 138, 0, 1
    "Sony NEX-5", 116, 0, 1
    "Sony NEX-3", 0, 0, 1
    "Sony NEX-5", 0, 0, 1
    "Sony NEX-6", 0, 0, 1
    "Sony NEX-7", 0, 0, 1
    "Sony NEX", 0, 0, 1
    "Sony SLT-A33", 0, 0, 1
    "Sony SLT-A35", 0, 0, 1
    "Sony SLT-A37", 0, 0, 1
    "Sony SLT-A55", 0, 0, 1
    "Sony SLT-A57", 0, 0, 1
    "Sony SLT-A58", 0, 0, 1
    "Sony SLT-A65", 0, 0, 1
    "Sony SLT-A77", 0, 0, 1
    "Sony SLT-A99", 0, 0, 1
    "YI M1", 0, 0, 1
    ];
name = make + " " + model;
entry = struct("found", false, "black", 0, "maximum", 0, "hasMatrix", false);
for k = 1:size(table, 1)
    if startsWith(name, table(k, 1))
        entry = struct("found", true, "black", str2double(table(k, 2)), ...
            "maximum", str2double(table(k, 3)), "hasMatrix", table(k, 4) == "1");
        return
    end
end
end
