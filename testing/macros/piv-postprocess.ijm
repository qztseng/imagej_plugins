// Post-processing from macros: every way of asking for the same thing must give the same file, and nothing may wait for a user.
// Argument: <PIV sample stack>|<output folder ending in />
a = split(getArgument(), "|"); sample = a[0]; out = a[1]; fails = 0; report = out + "result.txt"; File.saveString("", report);
function near(f, g) {		// files are rounded to 12 decimals, so processing a saved file can differ in the last digit
	if (!File.exists(f) || !File.exists(g)) return false;
	x = split(File.openAsString(f), " \n"); y = split(File.openAsString(g), " \n");
	if (x.length != y.length) return false;
	for (i = 0; i < x.length; i++) if (abs(parseFloat(x[i]) - parseFloat(y[i])) > 1e-9) return false;
	return true; }
size = "piv1=128 piv2=64 piv3=0 "; full = "piv1=128 sw1=128 vs1=64 piv2=64 sw2=64 vs2=32 piv3=0 sw3=0 vs3=0 correlation=0.6 ";
nmt = "normalized_median_test noise=0.2 threshold=1.5 ";
function check(name, ok) {
	if (ok) File.append("ok      " + name, report); else { File.append("FAILED  " + name, report); fails++; } }
function piv(command, options) {
	close("*"); open(sample); rename("s"); run("iterative PIV(" + command + ")...", options); }
function same(f, g) {
	if (!File.exists(f) || !File.exists(g)) return false;
	x = File.openAsString(f); y = File.openAsString(g);
	if (x == y) return true;
	return false; }

piv("Cross-correlation", size + "save=[" + out + "raw.txt]");
piv("Cross-correlation", size + nmt + "save=[" + out + "nmt.txt]");
ok = false; if (File.exists(out + "raw.txt") && File.exists(out + "nmt.txt") && !same(out + "raw.txt", out + "nmt.txt")) ok = true;
check("a test changes the result", ok);
piv("Cross-correlation", size + "what=[Normalized median test and replace invalid by median] noise=0.2 threshold=1.5 c1=3 c2=1 save=[" + out + "old.txt]");
ok = false; if (same(out + "old.txt", out + "nmt.txt")) ok = true;
check("macro of version 1 (what=...) ends and gives the same", ok);
piv("Cross-correlation", size + nmt);
check("no save= in the macro: no file dialog", true);
piv("Cross-correlation", size + nmt + "dynamic_mean_test c1=0.5 c2=1 repeat=2 save=[" + out + "both.txt]");
ok = false; if (File.exists(out + "both.txt") && !same(out + "both.txt", out + "nmt.txt")) ok = true;
check("both tests, repeated", ok);

b = out + "batch" + File.separator; File.makeDirectory(b);
piv("Advanced", full + "batch path=[" + b + "]");
ok = false; if (same(b + "s_PIV2_disp.txt", out + "raw.txt") && !File.exists(b + "s_PIV2_NMT_disp.txt") && !File.exists(b + "s_PIV2_DMT_disp.txt")) ok = true;
check("batch without post-processing", ok);
piv("Advanced", full + "batch postprocessing=NMT postprocessing_0=0.2 postprocessing_1=1.5 path=[" + b + "]");
ok = false; if (same(b + "s_PIV2_NMT_disp.txt", out + "nmt.txt")) ok = true;
check("batch, keys of version 1", ok);
File.delete(b + "s_PIV2_NMT_disp.txt");
piv("Advanced", full + "batch " + nmt + "path=[" + b + "]");
ok = false; if (same(b + "s_PIV2_NMT_disp.txt", out + "nmt.txt")) ok = true;
check("batch, new keys", ok);

run("Post-process saved PIV...", "input=[" + out + "raw.txt] " + nmt + "save_plots");
ok = false; if (near(out + "raw_post.txt", out + "nmt.txt") && File.exists(out + "raw_post_vPlot.tif")) ok = true;
check("saved file", ok);
d = out + "folder" + File.separator; File.makeDirectory(d); File.copy(out + "raw.txt", d + "a_disp.txt"); File.copy(out + "raw.txt", d + "b_disp.txt");
File.saveString("not a PIV file\n", d + "c_disp.txt"); r = out + "results" + File.separator;
run("Post-process saved PIV...", "input=[" + d + "] output=[" + r + "] " + nmt);
ok = false; if (near(r + "a_disp_post.txt", out + "nmt.txt") && near(r + "b_disp_post.txt", out + "nmt.txt") && !File.exists(r + "c_disp_post.txt")) ok = true;
check("folder", ok);
File.append("DONE, " + fails + " failed", report);
run("Quit");
