function settings = astrometrySettings(opts)
% astrometrySettings  Save where the index files are, and how to search them.
%
%   astrometrySettings saves the settings that describe this computer
%   rather than any one image: the folders that hold the index files,
%   and how much of them to search at once. solveImage and solveField
%   use the saved settings as the defaults of their IndexDirectory,
%   IndexFiles, InParallel and IndexMemoryLimit arguments; a value
%   passed in a call still takes precedence. Run it once after
%   installing the port and downloading the index files, and again only
%   if the index files move or more are added.
%
%   Syntax
%     astrometrySettings(Name=Value)
%     astrometrySettings()
%     settings = astrometrySettings(___)
%
%   astrometrySettings(Name=Value) saves the settings given and leaves
%   the others as they are. The settings are kept for this user across
%   MATLAB sessions.
%
%   astrometrySettings() prints the current settings.
%
%   settings = astrometrySettings(___) returns the current settings
%   instead of printing them.
%
%   Example
%     astrometrySettings(IndexDirectory=["indexes/5200", "indexes/4100"])
%
%   Name-Value Arguments
%     IndexDirectory - Folders that hold the index files
%       string array
%       Each folder must exist and hold at least one .fits file. Saved as
%       full paths. Searched in the order given; see solveField. An
%       empty value removes the setting. There is no built-in default:
%       until this or IndexFiles is saved, solveImage and solveField
%       need IndexDirectory or IndexFiles in each call.
%     IndexFiles - Specific index files to use
%       string array
%       Each file must exist. Saved as full paths. An empty value removes
%       the setting. If not saved, no files are added to those found in
%       IndexDirectory.
%     InParallel - Search all indexes at once
%       true | false
%       If not saved, false. See solveField.
%     IndexMemoryLimit - Index memory budget
%       positive scalar
%       In MB. If not saved, 2048. See solveField.
%     Reset - Remove every saved setting
%       false (default) | true
%       true removes the saved settings before any others given are
%       saved.
%
%   Output Arguments
%     settings - The current settings
%       struct with fields IndexDirectory, IndexFiles, InParallel and
%       IndexMemoryLimit: each the saved value, or the value used when
%       it is not saved.
%
%   Errors
%     astrometrySettings:notAFolder    An IndexDirectory folder does
%                                      not exist.
%     astrometrySettings:noIndexFiles  An IndexDirectory folder holds no
%                                      .fits files.
%     astrometrySettings:notAFile      An IndexFiles file does not
%                                      exist.
%
%   Porting Notes
%     Takes the place of the backend config file of astrometry.net's
%     solve-field (astrometry.cfg): IndexDirectory for its "add_path"
%     lines, IndexFiles for its "index" lines, and InParallel for its
%     "inparallel" line. Every .fits file in each folder is used, as
%     with its "autoindex" line. Its other settings ("cpulimit",
%     "minwidth", "maxwidth" and "depths") are not supported here;
%     Depth is a solveImage and solveField argument.
%
%     The settings are MATLAB preferences (setpref, group
%     "astrometrySettings"). MATLAB keeps preferences per release: when
%     a new release is installed, accept its offer to import the
%     previous release's settings, or run astrometrySettings again.
%
%   See also solveImage, solveField, setpref, getpref.

arguments
    opts.IndexDirectory (1,:) string {mustBeIndexFolders}
    opts.IndexFiles (1,:) string {mustBeIndexFiles}
    opts.InParallel (1,1) logical
    opts.IndexMemoryLimit (1,1) double {mustBePositive}
    opts.Reset (1,1) logical = false
end

prefGroup = "astrometrySettings";
if opts.Reset && ispref(prefGroup)
    rmpref(prefGroup);
end
if isfield(opts, "IndexDirectory")
    savePref(prefGroup, "IndexDirectory", fullFolderPaths(opts.IndexDirectory));
end
if isfield(opts, "IndexFiles")
    savePref(prefGroup, "IndexFiles", fullFilePaths(opts.IndexFiles));
end
if isfield(opts, "InParallel")
    savePref(prefGroup, "InParallel", opts.InParallel);
end
if isfield(opts, "IndexMemoryLimit")
    savePref(prefGroup, "IndexMemoryLimit", opts.IndexMemoryLimit);
end

% The values used when a setting is not saved.
current = struct("IndexDirectory", strings(1, 0), "IndexFiles", strings(1, 0), ...
    "InParallel", false, "IndexMemoryLimit", 2048);
names = string(fieldnames(current)).';
isSaved = false(size(names));
for k = 1:numel(names)
    if ispref(prefGroup, names(k))
        current.(names(k)) = getpref(prefGroup, names(k));
        isSaved(k) = true;
    end
end

if nargout > 0
    settings = current;
else
    showSettings(current, names, isSaved);
end
end

function savePref(prefGroup, name, value)
% Save VALUE as preference NAME; an empty VALUE removes the preference.
if isempty(value)
    if ispref(prefGroup, name)
        rmpref(prefGroup, name);
    end
else
    setpref(prefGroup, name, value);
end
end

function paths = fullFolderPaths(folders)
% The full path of each folder (dir reports the folder of its entries).
paths = strings(size(folders));
for k = 1:numel(folders)
    info = dir(folders(k));
    paths(k) = string(info(1).folder);
end
end

function paths = fullFilePaths(files)
% The full path of each file.
paths = strings(size(files));
for k = 1:numel(files)
    info = dir(files(k));
    paths(k) = string(fullfile(info.folder, info.name));
end
end

function showSettings(current, names, isSaved)
% Print each setting, one list element per line, marking unsaved ones.
fprintf("astrometrySettings:\n");
for k = 1:numel(names)
    value = current.(names(k));
    if isstring(value)
        lines = """" + value + """";
    elseif islogical(value)
        lines = string(value);
    else
        lines = string(value) + " MB";
    end
    if isempty(lines)
        lines = "(not set)";
    elseif ~isSaved(k)
        lines = lines + " (default)";
    end
    labels = [names(k) + ":", repmat("", 1, numel(lines) - 1)];
    fprintf("  %-17s %s\n", [labels; lines]);
end
if ~isSaved(1) && ~isSaved(2)
    fprintf("\nNo index files are set. Save their folders with\n" + ...
        "  astrometrySettings(IndexDirectory=[""folder1"", ""folder2"", ...])\n");
end
end

function mustBeIndexFolders(folders)
% Each folder exists and holds at least one .fits file.
for folder = folders
    if ~isfolder(folder)
        error("astrometrySettings:notAFolder", ...
            "IndexDirectory: ""%s"" is not a folder.", folder);
    end
    if isempty(dir(fullfile(folder, "*.fits")))
        error("astrometrySettings:noIndexFiles", ...
            "IndexDirectory: ""%s"" holds no .fits index files.", folder);
    end
end
end

function mustBeIndexFiles(files)
% Each file exists.
for file = files
    if ~isfile(file)
        error("astrometrySettings:notAFile", "IndexFiles: ""%s"" is not a file.", file);
    end
end
end
