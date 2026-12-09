param(
    [string]$Out = "C:\Users\xrysa\msglia8\Slides\MSGLIA_status_next_steps.pptx",
    [string]$PreviewDir = ""
)
$ErrorActionPreference = "Stop"
if (Test-Path $Out) { throw "File already exists, not overwriting: $Out" }

function U([string]$s) {
    $sup2 = [string][char]0x00B2
    $plus = [string][char]0x207A
    $s.Replace("{Ca}", "Ca$sup2$plus").Replace("{K}", "K$plus").Replace("->", [string][char]0x2192).Replace(" -- ", " " + [char]0x2013 + " ")
}
# PowerPoint colours are BGR
function RGB([int]$r, [int]$g, [int]$b) { $r + 256 * $g + 65536 * $b }
$navy = RGB 23 43 77
$grey = RGB 70 76 88
$light = RGB 242 244 248
$white = RGB 255 255 255

$app = New-Object -ComObject PowerPoint.Application
$pres = $app.Presentations.Add(0)
$pres.PageSetup.SlideWidth = 960
$pres.PageSetup.SlideHeight = 540

function Add-Text($slide, $text, $x, $y, $w, $h, $size, $color, $bold) {
    $box = $slide.Shapes.AddTextbox(1, $x, $y, $w, $h)
    $box.TextFrame.WordWrap = -1
    $r = $box.TextFrame.TextRange
    $r.Text = (U $text)
    $r.Font.Name = "Calibri"
    $r.Font.Size = $size
    $r.Font.Color.RGB = $color
    if ($bold) { $r.Font.Bold = -1 }
    return $box
}

function New-TitledSlide($index, $title) {
    $s = $pres.Slides.Add($index, 12)
    [void](Add-Text $s $title 40 24 880 50 28 $navy -1)
    $line = $s.Shapes.AddLine(44, 78, 916, 78)
    $line.Line.ForeColor.RGB = $navy
    $line.Line.Weight = 2
    return $s
}

function Add-Bullets($slide, [string[]]$items, $x, $y, $w, $h, $size) {
    $box = Add-Text $slide ($items -join "`r") $x $y $w $h $size $grey 0
    $p = $box.TextFrame.TextRange.ParagraphFormat
    $p.Bullet.Visible = -1
    $p.Bullet.Character = 8226
    $p.SpaceAfter = 8
    $box.TextFrame.Ruler.Levels.Item(1).FirstMargin = 0
    $box.TextFrame.Ruler.Levels.Item(1).LeftMargin = 16
}

function Add-Table($slide, $rows, $x, $y, [int[]]$widths, $size) {
    $nr = $rows.Count
    $nc = $widths.Count
    $total = ($widths | Measure-Object -Sum).Sum
    $shape = $slide.Shapes.AddTable($nr, $nc, $x, $y, $total, 30 * $nr)
    $t = $shape.Table
    for ($c = 1; $c -le $nc; $c++) { $t.Columns.Item($c).Width = $widths[$c - 1] }
    for ($r = 1; $r -le $nr; $r++) {
        for ($c = 1; $c -le $nc; $c++) {
            $cell = $t.Cell($r, $c).Shape
            $tr = $cell.TextFrame.TextRange
            $tr.Text = (U $rows[$r - 1][$c - 1])
            $tr.Font.Name = "Calibri"
            $tr.Font.Size = $size
            $cell.Fill.Solid()
            if ($r -eq 1) {
                $cell.Fill.ForeColor.RGB = $navy
                $tr.Font.Color.RGB = $white
                $tr.Font.Bold = -1
            } else {
                if ($r % 2 -eq 0) { $cell.Fill.ForeColor.RGB = $light } else { $cell.Fill.ForeColor.RGB = $white }
                $tr.Font.Color.RGB = $grey
                if ($c -eq 1) { $tr.Font.Bold = -1 }
            }
        }
    }
}

# ---- Slide 1 ----
$s = New-TitledSlide 1 "Astrocyte FUS model: current status"
[void](Add-Text $s "What works" 44 100 420 30 20 $navy -1)
Add-Bullets $s @(
    "FUS pressure -> membrane tension -> mechanosensitive channels (Piezo1/2, TRPV4, TRPA1)",
    "Channel parameters are read from a configuration file",
    "Pulse-locked responses in membrane voltage and {Ca}"
) 44 138 410 320 18
[void](Add-Text $s "Current limitations" 506 100 420 30 20 $navy -1)
Add-Bullets $s @(
    "Resting potential is about -64 mV (target about -75 mV) and does not fully recover after stimulation",
    "{Ca} amplitude is set by a fitted scaling factor",
    "Piezo1 switches on very abruptly with pressure",
    "TRPC activation is not yet physically justified",
    "Ultrasound frequency does not affect channel gating"
) 506 138 410 320 18
[void](Add-Text $s "Qualitative proof of concept: absolute values still need calibration and experimental validation." 44 480 872 30 16 $navy -1)

# ---- Slide 2 ----
$s = New-TitledSlide 2 "Astrocyte model: next steps"
Add-Table $s @(
    @("Step", "What we will do", "Why"),
    @("1. Resting state", "Define parameters for all cell compartments, including the fine processes", "Responses are only meaningful from a stable, realistic baseline"),
    @("2. Calcium", "Let each channel carry its own {Ca} fraction into the cell", "{Ca} would follow from the currents instead of a fitted factor"),
    @("3. Channels", "Refine Piezo1 and TRPV4 kinetics; revise or exclude TRPC", "More realistic activation and recovery"),
    @("4. Validation", "Pressure-response curve, one-channel-off simulations, comparison with published data", "Test whether the model agrees with experiments"),
    @("5. Multicellular", "Add functional microglia and extracellular signalling", "Study astrocyte-microglia interaction")
) 44 110 @(170, 392, 310) 17

# ---- Slide 3 ----
$s = New-TitledSlide 3 "Microglia model: what is still missing"
[void](Add-Text $s "In place: microglial morphologies and 12 microglia-specific mechanisms; microglia can be positioned around the astrocyte as structural elements." 44 90 872 50 16 $grey 0)
Add-Table $s @(
    @("Area", "Gap", "Needed"),
    @("Mechanosensing", "The compiled microglia library lacks the shared FUS field and channels (Piezo1/2, TRPV4, TRPA1, TRPC)", "Rebuild with shared and microglia mechanisms together"),
    @("{Ca} dynamics", "No {Ca} accumulation, so intracellular {Ca} stays constant", "Link {Ca} currents to an intracellular {Ca} model"),
    @("{Ca} handling", "PMCA, NCX, SOCE, L-type channels and ER store are not inserted in any configuration", "Add them to the configuration files"),
    @("Parameters", "No calibrated resting state or FUS parameter set", "Use microglia-specific literature and experimental data"),
    @("Interaction", "No signalling with astrocytes", "Extracellular ATP and {K} coupling")
) 44 148 @(170, 412, 290) 16
[void](Add-Text $s "Next steps: rebuild -> resting state -> FUS response of single microglia -> astrocyte-microglia coupling" 44 480 872 30 16 $navy -1)

$pres.SaveAs($Out)
if ($PreviewDir) {
    foreach ($sl in $pres.Slides) { $sl.Export((Join-Path $PreviewDir ("slide{0}.png" -f $sl.SlideIndex)), "PNG", 1280, 720) }
}
$pres.Close()
if ($app.Presentations.Count -eq 0) { $app.Quit() }
"saved $Out"
