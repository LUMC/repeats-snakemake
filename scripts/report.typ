#set document(
  title: "Repeat Tract Analysis Report",
  author: "LUMC"
)

#set page(
  paper: "a4",
  margin: (
    top: 20mm,
    bottom: 20mm,
    left: 18mm,
    right: 18mm
  )
)

#set text(
  font: "Arial",
  size: 10pt
)

#set par(
  justify: true,
  leading: 0.7em
)

// Report title
#align(right)[
  #image("/config/lumc-logo.jpg", height: 32mm)
]

#align(center)[
  #text(size: 24pt, weight: "bold")[
    Repeat tract analysis Report
  ]

  #text(size: 11pt, fill: gray)[
    Leids Universitair Medisch Centrum
  ]
]

#v(1em)

#let root-path(p) = if p.starts-with("/") { p } else { "/" + p }

#let sample = sys.inputs.at("sample")
#let qc-path = root-path(sys.inputs.at("qc_summary"))
#let markers = json(bytes(sys.inputs.at("markers")))
#let report-date = sys.inputs.at(
  "date",
  default: datetime.today().display("[day] [month repr:long] [year]"),
)

#grid(
  columns: (1fr, 1fr),
  [Report ID: #sample],
  align(right)[Date: #report-date]
)

#line(length: 100%, stroke: 0.8pt)

// SECTION 1: QUALITY CHECK

= 1. Quality Check

This section summarizes the quality results from fastqc.

#let qc = csv(qc-path, delimiter: "\t")

#table(
  columns: (1fr, 3fr),
  stroke: 0.5pt + gray,
  inset: 8pt,
  table.header([Status], [Inspection item]),
  ..qc.map(row => {
    let status = row.at(0)
    let status-color = if status == "PASS" {
      green
    } else if status == "WARN" {
      orange
    } else {
      red
    }
    (text(fill: status-color, weight: "bold")[#status], row.at(1))
  }).flatten(),
)

#v(1.5em)

// SECTION 2: ANALYSIS RESULTS

= 2. Analysis Results

#for marker in markers [
  == Gene #marker

  The following plots summarize the #marker repeat analysis.

  #let plot-dir = "/results/" + sample + "/plots/" + marker + "/"

  #align(center)[
    #image(plot-dir + "length_distribution.png", width: 100%)
    Repeat length
    #text(size: 8pt, fill: gray)[Combined repeat-length distribution]
  ]

  #v(1em)

  #align(center)[
    #image(plot-dir + "top_structures.png", width: 100%)
    Top structures
    #text(size: 8pt, fill: gray)[Top #marker repeat structures]
  ]

  #v(1em)

  #align(center)[
    #image(plot-dir + "breaks_in_top_structures.png", width: 100%)
    Break positions
    #text(size: 8pt, fill: gray)[Break positions in top structures]
  ]

  #v(1em)
]
