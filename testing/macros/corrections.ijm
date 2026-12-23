// Version 2's corrections, checked on images whose right answer is known. Argument: <unused>|<output folder ending in />|<part, or empty for all>
a = split(getArgument() + "| ", "|"); out = a[1]; part = String.trim(a[2]); fails = 0; report = out + "result.txt"; File.saveString("", report);
began = getTime();
function check(name, ok) {
	name += "   [" + round((getTime() - began) / 1000) + " s]";
	if (ok) File.append("ok      " + name, report); else { File.append("FAILED  " + name, report); fails++; } }
function wanted(p) { if (part == "" || part == p) return true; return false; }
function sel(title) {		// The system may bring another window to the front a moment after one was closed or opened, and
	// the next command would get the wrong image. So select until it stays, and report instead of waiting at an error message.
	for (i_ = 0; i_ < 100; i_++) {
		if (isOpen(title)) { selectWindow(title); wait(50); if (nImages > 0) if (getTitle() == title) return; }
		wait(50); }
	l_ = ""; for (i_ = 1; i_ <= nImages; i_++) { selectImage(i_); l_ += " [" + getTitle() + "]"; }
	File.append("FAILED  no window \"" + title + "\"; open images:" + l_, report); File.append("DONE, stopped", report);
	run("Quit"); wait(5000); exit(); }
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
if (wanted("threshold")) {
	for (o = 0; o < 2; o++) {
		extra = ""; if (o == 1) extra = " output";
		newImage("t", "8-bit black", 80, 60, 3);
		for (s = 1; s <= 3; s++) { setSlice(s); run("Macro...", "code=[v=x+" + 20 * s + "*(((floor(x/5)+floor(y/5))%2))+" + s + "] slice"); }
		run("Duplicate...", "title=single duplicate");
		sum = newArray(3);
		for (s = 1; s <= 3; s++) { sel("single"); setSlice(s); run("Duplicate...", "title=one"); sel("one"); run("adaptiveThr ", "using=Mean from=15 then=0"); getStatistics(n, sum[s - 1]); close("one"); }
		sel("t"); setSlice(1); run("adaptiveThr ", "using=Mean from=15 then=0" + extra + " stack");
		if (o == 1) sel("Mask");
		ok = nSlices == 3;
		if (ok) for (s = 1; s <= 3; s++) { setSlice(s); getStatistics(n, m, lo, hi); if (m != sum[s - 1] || lo != 0 || hi != 255) ok = false; }
		check("threshold: all slices" + extra, ok);
		if (o == 1) { sel("t"); setSlice(1); getStatistics(n, m, lo, hi); ok = false; if (hi < 255) ok = true; check("threshold: input unchanged with a mask", ok); }
		close("*");
	}
	newImage("t", "8-bit ramp", 80, 60, 2); setSlice(1); run("adaptiveThr ", "using=Mean from=15 then=0");
	setSlice(2); getStatistics(n, m, lo, hi); ok = false; run("Duplicate...", "title=d"); run("8-bit"); getHistogram(v, h, 256); if (h[0] + h[255] < 80 * 60) ok = true;
	check("threshold: without 'stack' only the current slice", ok);
	close("*");
}
function texture(w, h) {		// smooth random pattern, the same every time
	newImage("big", "32-bit black", w, h, 1); random("seed", 5);
	for (y = 0; y < h; y++) for (x = 0; x < w; x++) setPixel(x, y, random);
	run("Gaussian Blur...", "sigma=2"); run("Enhance Contrast...", "saturated=0"); }
function piece(name, x, y, w, h) { sel("big"); makeRectangle(x, y, w, h); run("Duplicate...", "title=" + name); sel(name); }
function column(file, c) {		// one column of a text file
	l = split(File.openAsString(file), "\n"); r = newArray(l.length);
	for (i = 0; i < l.length; i++) { t = split(l[i], " "); r[i] = parseFloat(t[c]); }
	return r; }
function worst(v, x) { m = 0; for (i = 0; i < v.length; i++) if (!(abs(v[i] - x) <= m)) m = abs(v[i] - x); return m; }

if (wanted("align")) {
	texture(260, 240);
	for (b = 0; b < 2; b++) {
		piece("s1", 20, 20, 200, 200); piece("s2", 13, 25, 200, 200); piece("s3", 24, 18, 200, 200);		// moved by 7,-5 and -4,2
		bits = "8-bit"; if (b == 1) bits = "16-bit";
		for (i = 1; i <= 3; i++) { sel("s" + i); setMinAndMax(0.3, 0.7); run(bits); }
		run("Images to Stack", "name=st title=s use"); sel("st");
		for (m = 0; m < 6; m++) if (m != 2) {		// plain cross-correlation prefers bright areas, not the best match
			run("Duplicate...", "title=c duplicate"); sel("c"); run("Clear Results");
			run("Align slices in stack...", "method=" + m + " windowsizex=70 windowsizey=60 x0=60 y0=65 sWindow=20 subPixel=false itpMethod=0 ref.slice=1 show=true");
			ok = false; if (nResults == 2) if (getResult("dX", 0) == -7 && getResult("dY", 0) == 5 && getResult("dX", 1) == 4 && getResult("dY", 1) == -2) ok = true;
			check("align " + bits + ", method " + m, ok); close("c"); sel("st");
		}
		close("st");
	}
	piece("s1", 20, 20, 200, 200); setMinAndMax(0.3, 0.7); run("16-bit"); run("Duplicate...", "title=s2"); run("Translate...", "x=0.5 y=0 interpolation=Bicubic");
	run("Images to Stack", "name=st title=s use"); sel("st");
	for (k = 0; k < 2; k++) {
		sel("st"); run("Duplicate...", "title=c duplicate"); sel("c"); run("Clear Results"); setSlice(2); v = getPixel(100, 100);
		run("Align slices in stack...", "method=5 windowsizex=70 windowsizey=60 x0=60 y0=65 swindow=20 subpixel=true itpmethod=" + k + " ref.slice=1 show=true");
		sel("c"); setSlice(2); ok = false; if (near(getResult("dX", 0), -0.5, 0.06) && getPixel(100, 100) != v) ok = true;
		check("align: half a pixel, interpolation " + k, ok); close("c");
	}
	sel("st"); run("Align slices in stack...", "method=5 windowsizex=70 windowsizey=60 x0=60 y0=65 swindow=20 subpixel=false itpmethod=0 ref.slice=1 show=false");
	check("align: show=false", true);
	close("*"); run("Clear Results");
}
if (wanted("match")) {
	texture(160, 140); run("Select None"); run("Subtract...", "value=5"); rename("big"); piece("tpl", 47, 61, 30, 24);	// all pixels negative
	names = newArray("Square difference", "Normalized square difference", "Cross correlation", "Normalized cross correlation", "Correlation coefficient", "Normalized correlation coefficient");
	for (m = 0; m < 6; m++) if (m != 2) {
		run("cvMatch_Template...", "image=big method=[" + names[m] + "] template=tpl output tolerence=0.1 threshold=0");
		ok = false; if (nResults == 1) if (getResult("X", 0) == 47 && getResult("Y", 0) == 61) ok = true;
		check("match, negative pixels: " + names[m], ok);
	}
	run("cvMatch_Template...", "image=big method=[Normalized correlation coefficient] template=tpl log multiple tolerence=0.1 threshold=2");
	ok = false; if (indexOf(getInfo("log"), "No match above") >= 0) ok = true; check("match: nothing found, with log", ok);
	close("*"); run("Clear Results");
}
if (wanted("fttc")) {
	nx = 16; ny = 12; random("seed", 3); u = newArray(nx * ny); v = newArray(nx * ny);
	for (i = 0; i < nx * ny; i++) { u[i] = random - 0.5; v[i] = random - 0.5; }
	d = out + "f" + File.separator; File.makeDirectory(d); f = ""; g = "";
	for (y = 0; y < ny; y++) for (x = 0; x < nx; x++) {
		p = "" + (24 + 16 * x) + " " + (24 + 16 * y) + " "; i = y * nx + x; k = y * nx + (nx - x) % nx;
		l = p + d2s(u[i], 6) + " " + d2s(v[i], 6); f += l + "\n"; g += p + d2s(-u[k], 6) + " " + d2s(v[k], 6) + "\n";
	}
	File.saveString(f, d + "a.txt"); File.saveString(g, d + "m.txt"); File.saveString(replace(f, "\\.", ","), d + "c.txt");
	n = newArray("a", "m", "c");
	for (i = 0; i < 3; i++) run("FTTC ", "pixel=0.1 poisson=0.5 young's=5000 regularization=0.000000001 select=[" + d + n[i] + ".txt]");
	a1 = column(d + "Traction_a.txt", 2); m1 = column(d + "Traction_m.txt", 2); worstT = 0; big = 0;
	for (y = 0; y < ny; y++) for (x = 0; x < nx; x++) { e = abs(a1[y * nx + x] + m1[y * nx + (nx - x) % nx]); if (!(e <= worstT)) worstT = e; big = maxOf(big, abs(a1[y * nx + x])); }
	ok = false; if (worstT < 1e-6 * big) ok = true;
	check("fttc: a mirrored field gives the mirrored traction (" + worstT / big + ")", ok);
	ok = false; if (File.openAsString(d + "Traction_a.txt") == File.openAsString(d + "Traction_c.txt")) ok = true;
	check("fttc: a file with decimal commas gives the same", ok);
	close("*");
}
if (wanted("piv")) {
	texture(600, 512); setMinAndMax(0.3, 0.7); run("8-bit");
	shift = newArray(40, 10); cmd = newArray("Cross-correlation", "Advanced");
	opt = newArray("piv1=128 piv2=64 piv3=0", "piv1=64 sw1=128 vs1=32 piv2=32 sw2=32 vs2=16 piv3=0 sw3=0 vs3=0 correlation=0.6");
	what = newArray("shift larger than the border", "template matching, then cross-correlation");
	for (k = 0; k < 2; k++) {
		piece("p1", 60, 0, 512, 512); piece("p2", 60 - shift[k], 0, 512, 512); run("Images to Stack", "name=st title=p use"); sel("st");
		run("Clear Results"); setResult("mine", 0, 7);
		run("iterative PIV(" + cmd[k] + ")...", opt[k] + " save=[" + out + "p" + k + ".txt]");
		w = worst(column(out + "p" + k + ".txt", 2), shift[k]); ok = false; if (w < 1) ok = true;
		check("piv: " + what[k] + " (worst error " + w + ")", ok);
		ok = false; if (nResults == 1) if (getResult("mine", 0) == 7) ok = true;
		check("piv: Results table kept", ok);
		close("st"); close("st_*"); close("Scale*");
	}
	close("*"); run("Clear Results");
}
if (wanted("contrast")) {
	// changing Brightness/Contrast must not change any result; clicking Apply changes the pixels, and then it does
	// (no image called "t": ImageJ may take it for a macro variable, because the label "title" starts with it)
	texture(600, 512); setMinAndMax(0.3, 0.7); run("8-bit"); rename("big");
	lo = newArray(0, 90, 90); hi = newArray(255, 140, 140);
	sum = newArray(3); score = newArray(3); al = newArray(3); f = newArray(3);
	for (k = 0; k < 3; k++) {		// 0: as it is, 1: contrast changed, 2: changed and applied
		piece("source", 100, 100, 200, 160); setMinAndMax(lo[k], hi[k]); if (k == 2) run("Apply LUT");
		run("Duplicate...", "title=thresholded"); sel("thresholded"); setMinAndMax(lo[k], hi[k]); if (k == 2) resetMinAndMax();
		run("adaptiveThr ", "using=Mean from=15 then=0"); getHistogram(v, h, 256); sum[k] = h[255]; close("thresholded");
		sel("source"); run("Duplicate...", "title=search"); sel("search"); setMinAndMax(lo[k], hi[k]); if (k == 2) resetMinAndMax();
		makeRectangle(47, 61, 30, 24); run("Duplicate...", "title=tpl"); sel("tpl"); setMinAndMax(lo[k], hi[k]); if (k == 2) resetMinAndMax();
		sel("search"); run("Select None");
		run("cvMatch_Template...", "image=search method=[Normalized correlation coefficient] template=tpl show output tolerence=0.1 threshold=0");
		sel("Match result"); getStatistics(area, score[k]);
		close("Match result"); close("tpl"); close("search"); close("source");
		for (j = 0; j < 2; j++) { piece("q" + j, 60 - 7 * j, 0, 512, 512); setMinAndMax(lo[k], hi[k]); if (k == 2) run("Apply LUT"); }
		run("Images to Stack", "name=qs title=q use"); sel("qs"); setMinAndMax(lo[k], hi[k]); if (k == 2) resetMinAndMax(); run("Clear Results");
		run("iterative PIV(Basic)...", "piv1=128 sw1=256 piv2=64 sw2=128 piv3=0 sw3=0 correlation=0.6 save=[" + out + "c" + k + ".txt]");
		f[k] = File.openAsString(out + "c" + k + ".txt"); close("Scale*"); close("qs_*"); sel("qs"); run("Clear Results");
		run("Align slices in stack...", "method=5 windowsizex=70 windowsizey=60 x0=60 y0=65 swindow=20 subpixel=true itpmethod=0 ref.slice=1 show=true");
		al[k] = getResult("dX", 0); close("qs"); run("Clear Results");
	}
	ok = false; if (sum[1] == sum[0] && sum[2] != sum[0]) ok = true; check("contrast: adaptive threshold (" + sum[0] + " " + sum[1] + " " + sum[2] + ")", ok);
	ok = false; if (score[1] == score[0] && score[2] != score[0]) ok = true; check("contrast: template matching (" + score[0] + " " + score[1] + " " + score[2] + ")", ok);
	ok = false; if (f[1] == f[0] && f[2] != f[0]) ok = true; check("contrast: PIV", ok);
	ok = false; if (al[1] == al[0] && al[2] != al[0]) ok = true; check("contrast: align (" + al[0] + " " + al[1] + " " + al[2] + ")", ok);
	close("*");
}
File.append("DONE, " + fails + " failed", report);
run("Quit");
