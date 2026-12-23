// Version 2's corrections, checked on images whose right answer is known. Argument: <unused>|<output folder ending in />|<part, or empty for all>
a = split(getArgument() + "| ", "|"); out = a[1]; part = String.trim(a[2]); fails = 0; report = out + "result.txt"; File.saveString("", report);
function check(name, ok) {
	if (ok) File.append("ok      " + name, report); else { File.append("FAILED  " + name, report); fails++; } }
function wanted(p) { if (part == "" || part == p) return true; return false; }
function near(x, y, d) { if (abs(x - y) <= d) return true; return false; }

if (wanted("focus")) {
	// checkerboards 100 +- c have the normalised variance c*c/100; the best slice is the 4th of 6
	c = newArray(10, 20, 30, 40, 30, 20); types = newArray("8-bit", "16-bit", "32-bit", "RGB");
	for (t = 0; t < 4; t++) {
		newImage("f", types[t] + " black", 64, 64, 6);
		for (s = 1; s <= 6; s++) { setSlice(s); run("Macro...", "code=[v=100+" + c[s - 1] + "*(((x+y)%2)*2-1)] slice"); }
		run("Find focused slices", "select=5 variance=0 log");
		ok = false; if (nSlices == 6 && startsWith(getTitle(), "Focused")) ok = true;
		for (s = 1; s <= nSlices; s++) { setSlice(s); if (!endsWith(getInfo("slice.label"), "_" + s)) ok = false; }
		check("focus " + types[t] + ": slices in order", ok);
		selectWindow("Find_Focus"); ok = Table.size == 6;
		if (ok) for (s = 0; s < 6; s++) if (!near(Table.get("Variance", s), c[s] * c[s] / 100, 1e-4)) ok = false;
		check("focus " + types[t] + ": variance", ok);
		run("Close"); close("*");
	}
	newImage("f", "8-bit black", 64, 64, 6);
	for (s = 1; s <= 6; s++) { setSlice(s); run("Macro...", "code=[if(x>=32) v=100+" + c[s - 1] + "*(((x+y)%2)*2-1)] slice"); }
	makeRectangle(32, 0, 32, 64); run("Find focused slices", "select=80 variance=0 table_only");
	ok = false; if (nImages == 1) ok = true; check("focus: table only, no image", ok);
	selectWindow("Find_Focus"); ok = Table.size == 1; if (ok) ok = near(Table.get("Variance", 0), 16, 1e-4);
	check("focus: only the pixels in the ROI count", ok);
	run("Close"); close("*");
}
File.append("DONE, " + fails + " failed", report);
run("Quit");
