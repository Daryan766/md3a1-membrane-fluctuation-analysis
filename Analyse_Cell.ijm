// Analyse Cell: membrane fluctuation index of one cell (Fiji / ImageJ macro)
// AI use: written by Claude (Anthropic); see README.md.
//
// Interactive use
//   1. Open the movie and draw a rectangle round one cell, wide enough for its blebs in every frame.
//   2. Run the macro. Fill in the cell name, cell type and membrane channel.
//   3. Draw an oval round any neighbouring cell in the box and press T, then click OK.
//   4. On frame 1, draw an oval round the outside of the cell, then click OK.
//   5. Look through the edge stack, confirm the angles to exclude, then click OK.
// Batch use: run_all_cells.ijm passes the same choices as an argument string.
//
// Method
//   Part 1  Duplicate the membrane channel, blank neighbours, register to frame 1
//           (StackReg, rigid body), polar transform about the cell centre.
//   Part 2  Subtract the background of each frame, blur, Li threshold, remove specks,
//           fill holes, Find Edges, turn so that x = angle and y = distance.
//   Part 3  Outermost edge at each angle = membrane radius. Divide by the cell's mean
//           radius, take the SD over time at each angle, average over angles.
//
// Output: <cell>.tif, <cell>_polar.tif, <cell>_edges.tif, <cell>_membrane_table.csv
//         and one row in the results table.

requires("1.53");
arg = getArgument();
auto = (arg != "");                       // an argument means batch use

// ---------- batch parameters ----------
pName = ""; pType = ""; pChan = 2; pOut = ""; pRes = "";
pCrop = ""; pCentre = ""; pBlank = ""; pExcl = ""; pRegister = true;
if (auto) {
    parts = split(arg, ";");
    for (i = 0; i < parts.length; i++) {
        kv = split(parts[i], "=");
        k = kv[0];
        v = "";
        if (kv.length > 1) v = kv[1];
        if (k == "name") pName = v;
        if (k == "type") pType = v;
        if (k == "channel") pChan = parseInt(v);
        if (k == "out") pOut = v;
        if (k == "results") pRes = v;
        if (k == "crop") pCrop = v;
        if (k == "centre") pCentre = v;
        if (k == "blank") pBlank = v;
        if (k == "exclude") pExcl = v;
        if (k == "register") pRegister = (v == "1");
    }
}

if (nImages == 0) exit("Open the movie first.");
orig = getImageID();
origTitle = getTitle();
imageLabel = origTitle;
k = indexOf(imageLabel, "_MMStack");
if (k > 0) imageLabel = substring(imageLabel, 0, k);

// ---------- crop box ----------
if (auto) {
    c = split(pCrop, ",");
    cropX = parseInt(c[0]); cropY = parseInt(c[1]);
    cropW = parseInt(c[2]); cropH = parseInt(c[3]);
    makeRectangle(cropX, cropY, cropW, cropH);
} else {
    if (selectionType() != 0) exit("Draw a RECTANGLE round one cell on the movie first, then run Analyse Cell again.");
    getSelectionBounds(cropX, cropY, cropW, cropH);
}

// ---------- settings ----------
selectImage(orig);
outDir = getDirectory("image");            // folder the movie came from
if (outDir == "") outDir = File.directory;
resFile = File.getParent(outDir) + File.separator + "fluctuation_results.csv";
cellName = "cell"; cellType = "unknown"; chan = 2; register = true;
sigma = 2;                                // Gaussian blur, px
minSize = 2000;                           // smallest object kept, px
if (auto) {
    cellName = pName; cellType = pType; chan = pChan; register = pRegister;
    outDir = pOut; resFile = pRes;
} else {
    Dialog.create("Analyse Cell");
    Dialog.addString("Cell name (e.g. cell2):", "cell");
    Dialog.addChoice("Cell type:", newArray("endoderm", "mesoderm", "unknown"), "unknown");
    Dialog.addNumber("Membrane channel:", 2);
    Dialog.addCheckbox("Register with StackReg", true);
    Dialog.addDirectory("Save files in:", outDir);
    Dialog.addFile("Results table (CSV):", resFile);
    Dialog.addNumber("Gaussian sigma:", 2);
    Dialog.addNumber("Smallest object kept (px):", 2000);
    Dialog.show();
    cellName = Dialog.getString(); cellType = Dialog.getChoice();
    chan = Dialog.getNumber(); register = Dialog.getCheckbox();
    outDir = Dialog.getString(); resFile = Dialog.getString();
    sigma = Dialog.getNumber(); minSize = Dialog.getNumber();
}
if (!endsWith(outDir, File.separator)) outDir = outDir + File.separator;
if (!auto) {
    if (File.exists(outDir + cellName + ".tif")) {
        if (!getBoolean(cellName + ".tif already exists in that folder. Overwrite?")) exit("Stopped: choose another cell name.");
    }
}

// ---------- Part 1a: duplicate the membrane channel, all frames ----------
selectImage(orig);
getDimensions(w0, h0, nc, nz, nt);
if (nc > 1) run("Duplicate...", "title=" + cellName + " duplicate channels=" + chan + " frames=1-" + nt);
else run("Duplicate...", "title=" + cellName + " duplicate");
cell = getImageID();
run("Select None");
run("Set Scale...", "distance=0 known=0 unit=pixel");
nF = nSlices;

// ---------- Part 1b: blank neighbouring cells ----------
bcx = newArray(0); bcy = newArray(0); br = newArray(0);
if (auto) {
    if (pBlank != "") {
        ovals = split(pBlank, "|");
        for (b = 0; b < ovals.length; b++) {
            o = split(ovals[b], ",");
            makeOval(parseInt(o[0]), parseInt(o[1]), parseInt(o[2]), parseInt(o[3]));
            blankSelection();
            bcx = Array.concat(bcx, parseInt(o[0]) + parseInt(o[2])/2);
            bcy = Array.concat(bcy, parseInt(o[1]) + parseInt(o[3])/2);
            br  = Array.concat(br, maxOf(parseInt(o[2]), parseInt(o[3]))/2);
        }
    }
} else {
    roiManager("reset");
    setTool("oval");
    waitForUser("Neighbouring cells",
        "If another cell (or bright object) is inside the box:\n" +
        "  draw an oval round it and press T (adds it to the ROI Manager).\n" +
        "  Repeat for each one. Scroll through frames to cover where it goes.\n \n" +
        "If there are none, just click OK.");
    nb = roiManager("count");
    for (b = 0; b < nb; b++) {
        selectImage(cell);
        roiManager("select", b);
        getSelectionBounds(sx, sy, sw, sh);
        blankSelection();
        bcx = Array.concat(bcx, sx + sw/2); bcy = Array.concat(bcy, sy + sh/2); br = Array.concat(br, maxOf(sw, sh)/2);
    }
    roiManager("reset");
}
selectImage(cell);
run("Select None");

// ---------- Part 1c: register to frame 1 (StackReg, rigid body) ----------
if (register) {
    med = newArray(nF);
    for (i = 1; i <= nF; i++) {
        setSlice(i);
        List.setMeasurements;
        med[i-1] = List.getValue("Median");
    }
    setSlice(1);
    run("StackReg ", "transformation=[Rigid Body]");
    selectImage(cell);
    for (i = 1; i <= nF; i++) {           // StackReg leaves empty corners: fill with the frame median
        setSlice(i);
        run("Macro...", "code=[if (v<1) v=" + med[i-1] + ";] slice");
    }
    setSlice(1);
}

// ---------- Part 1d: cell centre ----------
if (auto) {
    c = split(pCentre, ",");
    cx = parseInt(c[0]); cy = parseInt(c[1]); R = parseFloat(c[2]);
} else {
    setSlice(1);
    setTool("oval");
    waitForUser("Cell outline",
        "On FRAME 1, draw an oval round the OUTSIDE of the cell\n" +
        "(Edit > Selection > Fit Circle helps), then click OK.");
    if (selectionType() < 0 || selectionType() > 4) exit("No oval found. Run Analyse Cell again.");
    getSelectionBounds(sx, sy, sw, sh);
    cx = round(sx + sw/2); cy = round(sy + sh/2); R = (sw + sh)/4;
    run("Select None");
}
saveAs("Tiff", outDir + cellName + ".tif");
cell = getImageID();

// ---------- Part 1e: polar transform ----------
setBatchMode(true);
for (i = 1; i <= nF; i++) {
    selectImage(cell);
    setSlice(i);
    run("Polar Transformer", "method=Polar degrees=360 center_x=" + cx + " center_y=" + cy + " for_polar_transforms, number=360");
    rename("PolarSlice#" + i);
}
run("Images to Stack", "name=" + cellName + "_polar title=PolarSlice use");
saveAs("Tiff", outDir + cellName + "_polar.tif");
polar = getImageID();

// ---------- Part 2: isolate the membrane ----------
run("Enhance Contrast", "saturated=0.35 process_all use");
run("8-bit");
pw = getWidth(); ph = getHeight();             // pw = distance, ph = angle
bx0 = round(1.4 * R);                      // background = beyond 1.4 x the cell radius
if (bx0 > pw - 20) bx0 = pw - 20;
for (i = 1; i <= nF; i++) {
    setSlice(i);
    makeRectangle(bx0, 0, pw - bx0, ph);
    List.setMeasurements;
    bg = List.getValue("Median");
    run("Select None");
    run("Subtract...", "value=" + bg + " slice");
}
run("Gaussian Blur...", "sigma=" + sigma + " stack");
setOption("BlackBackground", false);
run("Convert to Mask", "method=Li background=Dark calculate");
run("Analyze Particles...", "size=" + minSize + "-Infinity show=Masks stack");
run("Fill Holes", "stack");
run("Find Edges", "stack");
run("Rotate 90 Degrees Left");
run("Flip Vertically", "stack");
saveAs("Tiff", outDir + cellName + "_edges.tif");
edges = getImageID();

// ---------- Part 3a: membrane distance per angle and frame ----------
w = getWidth(); h = getHeight();               // w = 360 angles, h = distance
vals = newArray(w * nF);
for (s = 1; s <= nF; s++) {
    setSlice(s);
    for (x = 0; x < w; x++) {
        r = NaN;
        for (y = h - 2; y >= 0; y--) {
            if (getPixel(x, y) > 0) { r = y; y = -1; }
        }
        vals[(s-1)*w + x] = r;
    }
}

// ---------- Part 3b: suggest angles to exclude (edge reaches a blanked neighbour) ----------
autoExcl = "";
for (b = 0; b < bcx.length; b++) {
    d0 = sqrt(pow(bcx[b]-cx, 2) + pow(bcy[b]-cy, 2));
    if (d0 <= br[b]) continue;
    a0 = atan2(bcy[b]-cy, bcx[b]-cx) * 180 / PI;
    half = asin(br[b] / d0) * 180 / PI;
    touched = false;
    for (a = floor(a0 - half); a <= Math.ceil(a0 + half); a++) {
        aa = ((a % 360) + 360) % 360;
        for (s = 1; s <= nF; s++) {
            r = vals[(s-1)*w + aa];
            if (!isNaN(r)) {
                px = cx + r * cos(aa * PI / 180);
                py = cy + r * sin(aa * PI / 180);
                if (sqrt(pow(px-bcx[b], 2) + pow(py-bcy[b], 2)) <= br[b] + 3) touched = true;
            }
        }
    }
    if (touched) {
        lo = ((floor(a0 - half) % 360) + 360) % 360;
        hi = ((Math.ceil(a0 + half) % 360) + 360) % 360;
        autoExcl = autoExcl + lo + "-" + hi + " ";
    }
}
autoExcl = String.trim(autoExcl);

if (auto) {
    exclStr = pExcl;
} else {
    setBatchMode("show");
    Dialog.create("Angles to exclude");
    Dialog.addMessage("Look through " + cellName + "_edges (x = angle, y = distance from centre).\n" +
        "Exclude angles where the cell reaches toward or touches a neighbour.\n" +
        "Suggested (edge reaches a blanked neighbour): " + autoExcl + "\n" +
        "Format: ranges in degrees separated by spaces, e.g.  44-110 300-320\n" +
        "Leave empty to use all angles.");
    Dialog.addString("Angles to exclude:", autoExcl, 30);
    Dialog.show();
    exclStr = String.trim(Dialog.getString());
}
excl = newArray(w);                             // 1 = excluded
if (exclStr != "") {
    rs = split(exclStr, " ,;");
    for (q = 0; q < rs.length; q++) {
        ab = split(rs[q], "-");
        lo = parseInt(ab[0]); hi = parseInt(ab[ab.length-1]);
        if (hi >= lo) {
            for (a = lo; a <= hi; a++) excl[a % w] = 1;
        } else {                          // range runs through 0 degrees
            for (a = lo; a < w; a++) excl[a] = 1;
            for (a = 0; a <= hi; a++) excl[a] = 1;
        }
    }
}

// ---------- Part 3c: normalise, SD at each angle, mean SD ----------
tAll = 0; nAll = 0; tUse = 0; nUse = 0;
for (s = 1; s <= nF; s++) {
    for (x = 0; x < w; x++) {
        r = vals[(s-1)*w + x];
        if (!isNaN(r)) {
            tAll += r; nAll++;
            if (excl[x] == 0) { tUse += r; nUse++; }
        }
    }
}
meanAll = tAll / nAll;
meanUse = tUse / nUse;
sdAll = newArray(w); sdUse = newArray(w);
sAll = 0; cAll = 0; sUse = 0; cUse = 0;
for (x = 0; x < w; x++) {
    v = newArray(0);
    for (s = 1; s <= nF; s++) {
        r = vals[(s-1)*w + x];
        if (!isNaN(r)) v = Array.concat(v, r);
    }
    if (v.length > 1) {
        Array.getStatistics(v, mn, mx, m, st);
        sdAll[x] = st / meanAll; sAll += sdAll[x]; cAll++;
        sdUse[x] = st / meanUse;
        if (excl[x] == 0) { sUse += sdUse[x]; cUse++; }
    } else {
        sdAll[x] = NaN; sdUse[x] = NaN;
    }
}
avgAll = sAll / cAll;
avgUse = sUse / cUse;

// ---------- per-cell table ----------
Table.create("Membrane");
ang = newArray(w); inc = newArray(w);
for (x = 0; x < w; x++) { ang[x] = x * 360 / w; inc[x] = 1 - excl[x]; }
Table.setColumn("Angle", ang);
Table.setColumn("Included", inc);
for (s = 1; s <= nF; s++) {
    col = newArray(w);
    for (x = 0; x < w; x++) col[x] = vals[(s-1)*w + x];
    Table.setColumn("t" + s + "_px", col);
}
for (s = 1; s <= nF; s++) {
    col = newArray(w);
    for (x = 0; x < w; x++) col[x] = vals[(s-1)*w + x] / meanUse;
    Table.setColumn("t" + s + "_norm", col);
}
Table.setColumn("SD_norm", sdUse);
Table.update;
Table.save(outDir + cellName + "_membrane_table.csv", "Membrane");

// ---------- results row ----------
header = "cell,movie,cell_type,mean_radius_px,index_all_angles,index,excluded_angles,suggested_exclusion";
if (!File.exists(resFile)) File.saveString(header + "\n", resFile);
row = cellName + "," + imageLabel + "," + cellType + "," + d2s(meanUse, 2) + "," + d2s(avgAll, 5) + "," +
      d2s(avgUse, 5) + "," + exclStr + "," + autoExcl;
File.append(row, resFile);

print(cellName + " (" + cellType + ", " + imageLabel + "): fluctuation index " + d2s(avgUse, 5));
if (!auto) setBatchMode("exit and display");

// ---------- helper ----------
function blankSelection() {
    // fill the current selection in every frame with that frame's own median
    t = selectionType();
    getSelectionCoordinates(xs, ys);
    for (i = 1; i <= nSlices; i++) {
        setSlice(i);
        run("Select None");
        List.setMeasurements;
        med = List.getValue("Median");
        makeSelection(t, xs, ys);
        setSlice(i);
        run("Set...", "value=" + med + " slice");
    }
    run("Select None");
}
