// Run all cells: applies Analyse_Cell.ijm to every cell in cells.csv (Fiji / ImageJ macro)
// AI use: written by Claude (Anthropic); see README.md.
//
// Fiji:  Plugins > Macros > Run..., then choose the movie folder and the results folder.
// Shell: fiji -batch run_all_cells.ijm "movies=/path/to/movies;results=/path/to/results"
//
// Each cell is analysed twice: with StackReg (results/registered) and without
// (results/unregistered). Needs the StackReg, TurboReg and Polar Transformer plugins.

var movies;                             // rows of movies.csv, also used in movieField()

codeDir = File.getParent(getInfo("macro.filepath")) + File.separator;
arg = getArgument();
if (arg != "") {
    parts = split(arg, ";");
    movieDir = substring(parts[0], lengthOf("movies="));
    resultDir = substring(parts[1], lengthOf("results="));
} else {
    movieDir = getDirectory("Folder with the movies");
    resultDir = getDirectory("Folder for the results");
}
if (!endsWith(movieDir, File.separator)) movieDir = movieDir + File.separator;
if (!endsWith(resultDir, File.separator)) resultDir = resultDir + File.separator;
File.makeDirectory(resultDir);

movies = split(File.openAsString(codeDir + "movies.csv"), "\n");
cells = split(File.openAsString(codeDir + "cells.csv"), "\n");

modes = newArray("registered", "unregistered");
for (m = 0; m < modes.length; m++) {
    outDir = resultDir + modes[m] + File.separator;
    table = outDir + "fluctuation_index.csv";
    File.makeDirectory(outDir);
    if (File.exists(table)) File.delete(table);     // Analyse_Cell appends one row per cell

    openMovie = "";
    movie = 0;
    for (c = 1; c < cells.length; c++) {
        f = split(cells[c], ",");
        if (f[1] != openMovie) {
            run("Close All");
            path = movieDir + movieField(f[1], 1);
            run("Bio-Formats Importer", "open=[" + path + "] color_mode=Default view=Hyperstack stack_order=XYCZT use_virtual_stack");
            movie = getImageID();
            openMovie = f[1];
        }
        selectImage(movie);
        settings = "name=" + f[0] + ";type=" + f[2] + ";channel=" + movieField(f[1], 2) +
            ";out=" + outDir + ";results=" + table + ";register=" + (m == 0) +
            ";crop=" + f[3] + "," + f[4] + "," + f[5] + "," + f[6] +
            ";centre=" + f[7] + "," + f[8] + "," + f[9] +
            ";blank=" + noneToEmpty(replace(f[10], " ", ",")) +
            ";exclude=" + noneToEmpty(f[11]);
        runMacro(codeDir + "Analyse_Cell.ijm", settings);
        closeAllExcept(movie);
    }
}
run("Close All");
print("All cells done.");

// ---------- helpers ----------
function movieField(name, column) {
    for (k = 1; k < movies.length; k++) {
        row = split(movies[k], ",");
        if (row[0] == name) return row[column];
    }
    exit("Movie not in movies.csv: " + name);
}

function noneToEmpty(text) {
    if (text == "none") return "";
    return text;
}

function closeAllExcept(id) {
    for (k = nImages; k >= 1; k--) {
        selectImage(k);
        if (getImageID() != id) close();
    }
}
