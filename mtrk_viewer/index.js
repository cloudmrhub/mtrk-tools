import data from "./miniflash.json" with { type: 'json' };
import { createJSONEditor } from 'https://cdn.jsdelivr.net/npm/vanilla-jsoneditor/standalone.js'

// Returns data[section][name], or throws an error naming what is missing.
function lookup(data, section, name, where) {
    if (!data[section] || !(name in data[section])) {
        throw new Error(`${where}: "${name}" is not defined in "${section}".`);
    }
    return data[section][name];
}

// Yields the plottable steps of a block in the order in which they are played,
// expanding loops and run_block calls. "counters" holds the values of the loop
// counters at the time a step is yielded.
function* walk_steps(data, block_name, steps, counters, call_stack) {
    const where = `Block "${block_name}"`;
    if (!Array.isArray(steps)) {
        throw new Error(`${where} has no list of steps.`);
    }

    // events are sorted by their time; loops, run_block and submit stay in place
    let events = [];
    function* flush() {
        events.sort((a, b) => a.time - b.time);
        yield* events;
        events = [];
    }

    for (const step of steps) {
        if (step.action == "rf" || step.action == "grad" || step.action == "adc" || step.action == "mark") {
            let time = step.time;
            if (typeof time === 'object' && time.type === "equation") {
                time = evaluate_named_equation(data, time.equation, counters, where);
            }
            events.push({...step, time: time, block_name: block_name});
            continue;
        }
        yield* flush();
        if (step.action == "loop") {
            for (let i=0; i<step.range; i++) {
                counters[step.counter] = i;
                yield* walk_steps(data, block_name, step.steps, counters, call_stack);
            }
        } else if (step.action == "run_block") {
            const block = lookup(data, "instructions", step.block, where);
            if (call_stack.includes(step.block)) {
                throw new Error(`${where} runs block "${step.block}", which leads to an endless recursion.`);
            }
            yield* walk_steps(data, step.block, block.steps, counters, [...call_stack, step.block]);
        } else if (step.action == "submit") {
            yield {...step, block_name: block_name};
        }
        // TODO: deal with init, sync and calc
    }
    yield* flush();
}

function plot_sequence(data) {
    for (const section of ["instructions", "objects", "arrays"]) {
        if (!data || typeof data[section] !== 'object') {
            throw new Error(`The file has no "${section}" section.`);
        }
    }
    const main_name = ["main", "Main"].find(name => name in data["instructions"]);
    if (main_name === undefined) {
        throw new Error('The "instructions" section has no "main" block.');
    }

    // gradient raster time [us]; 10 us for files which do not state it
    const step_size = (data["system"] && data["system"]["grt_us"]) || 10;

    // storing the objects
    const objects = data["objects"];

    var rf_data = [0];
    var slice_data = [0];
    var phase_data = [0];
    var readout_data = [0];
    var adc_data = [0];

    var rf_data_x = [0];
    var slice_data_x = [0];
    var phase_data_x = [0];
    var readout_data_x = [0];
    var adc_data_x = [0];


    // Arrays to store object info for hover text
    var rf_text = [""];
    var slice_text = [""];
    var phase_text = [""];
    var readout_text = [""];
    var adc_text = [""];

    let running_time = 0;
    let rep_max = 0;
    // current values of the loop counters, used by the equations
    var counter_to_rep = {};
    const steps = walk_steps(data, main_name, data["instructions"][main_name].steps,
                             counter_to_rep, [main_name]);

    for (const item of steps) {
        const where = `Block "${item["block_name"]}"`;
        if (item["action"] == "rf") {
            let object = item["object"];
            let rf_object = lookup(data, "objects", object, where);
            let flip_angle = parseFloat(rf_object["flipangle"]);
            // magnitude and phase of each sample follow each other
            let samples = lookup(data, "arrays", rf_object["array"], `Object "${object}"`)["data"];
            let count = samples.length / 2;
            let dwell = rf_object["duration"] / count / step_size;
            let start = item["time"]/step_size;
            rf_data.push(0);
            rf_text.push(object);
            rf_data_x.push(start + running_time);
            for (let i=0; i<count; i++) {
                rf_data.push(samples[2*i] * flip_angle);
                rf_text.push(object);
                rf_data_x.push(start + running_time + i*dwell);
            }
            rf_data.push(0);
            rf_text.push(object);
            rf_data_x.push(start + running_time + count*dwell);
            rep_max = Math.max(rep_max, start + rf_object["duration"]/step_size);
        } else if(item["axis"] == "slice" || item["axis"] == "phase" || item["axis"] == "read") {
            let start = item["time"]/step_size;
            let object = item["object"];
            let amplitude = parseFloat(lookup(data, "objects", object, where)["amplitude"]);

            // Updating the amplitude if available in the step.
            if ("amplitude" in item) {
                if (item["amplitude"] === "flip") {
                    amplitude = amplitude * -1;
                }
                else if ("equation" in item["amplitude"]) {
                    var equation_name = item["amplitude"]["equation"]
                    amplitude = evaluate_named_equation(data, equation_name, counter_to_rep, where);
                    data["objects"][object]["amplitude"] = amplitude;
                }
            }

            let array_name = data["objects"][object]["array"];
            let array_data = lookup(data, "arrays", array_name, `Object "${object}"`)["data"].map(function(x) { return x * amplitude});

            for (let i=0; i<array_data.length; i++) {
                if (item["axis"] == "slice") {
                    slice_data.push(array_data[i]);
                    slice_text.push(object);
                    slice_data_x.push(start + running_time);
                } else if (item["axis"] == "phase") {
                    phase_data.push(array_data[i]);
                    phase_text.push(object);
                    phase_data_x.push(start + running_time);
                } else if (item["axis"] == "read") {
                    readout_data.push(array_data[i]);
                    readout_text.push(object);
                    readout_data_x.push(start + running_time);
                }
                start++;
            }
            rep_max = Math.max(rep_max, start - 1);
        } else if (item["action"] == "adc") {
            let start = item["time"]/step_size;
            let object = item["object"];
            let duration = lookup(data, "objects", object, where)["duration"]/step_size;

            adc_data.push(0);
            adc_text.push(0);
            adc_data_x.push(start + running_time - 1);
            for (let i=0; i<duration; i++) {
                adc_data.push(1);
                adc_text.push(object);
                adc_data_x.push(start + running_time);
                start += 1;
            }
            adc_data.push(0);
            adc_text.push(0);
            adc_data_x.push(start + running_time);
            rep_max = Math.max(rep_max, start);
        } else if (item["action"] == "mark") {
            rep_max = Math.max(rep_max, item["time"]/step_size);
        } else if (item["action"] == "submit") {
            running_time += rep_max;
            rep_max = 0;
        }
    }

    // remove the (0,0) point if there is no data for the line and add (block_offset_time,0) point if there is.
    if (rf_data.length == 1) {
        rf_data.shift();
        rf_data_x.shift();
        rf_text.shift();
    } else {
        rf_data.push(0);
        rf_data_x.push(running_time);
        rf_text.push("");
    }
    if (slice_data.length == 1) {
        slice_data.shift();
        slice_data_x.shift();
        slice_text.shift();
    } else {
        slice_data.push(0);
        slice_data_x.push(running_time);
        slice_text.push("");
    }
    if (phase_data.length == 1) {
        phase_data.shift();
        phase_data_x.shift();
        phase_text.shift();
    } else {
        phase_data.push(0);
        phase_data_x.push(running_time);
        phase_text.push("");
    }
    if (readout_data.length == 1) {
        readout_data.shift();
        readout_data_x.shift();
        readout_text.shift();
    } else {
        readout_data.push(0);
        readout_data_x.push(running_time);
        readout_text.push("");
    }
    if (adc_data.length == 1) {
        adc_data.shift();
        adc_data_x.shift();
        adc_text.shift();
    } else {
        adc_data.push(0);
        adc_data_x.push(running_time);
        adc_text.push("");
    }

    // divide all the x data by 100 to get the time in ms
    rf_data_x = rf_data_x.map(x => x/100);
    slice_data_x = slice_data_x.map(x => x/100);
    phase_data_x = phase_data_x.map(x => x/100);
    readout_data_x = readout_data_x.map(x => x/100);
    adc_data_x = adc_data_x.map(x => x/100);

    const plot_rf_data = {
        x: rf_data_x,
        y: rf_data,
        xaxis: 'x1',
        yaxis: 'y1',
        type: 'scatter',
        name: 'RF pulse',
        text: rf_text,
        hovertemplate: '<b> %{text}</b><br> %{y:.2f}<extra></extra>'
    };

    const plot_slice_data = {
        x: slice_data_x,
        y: slice_data,
        xaxis: 'x2',
        yaxis: 'y2',
        type: 'scatter',
        name: 'slice',
        text: slice_text,
        hovertemplate: '<b> %{text}</b><br> %{y:.2f}<extra></extra>'
    };

    const plot_phase_data = {
        x: phase_data_x,
        y: phase_data,
        xaxis: 'x3',
        yaxis: 'y3',
        type: 'scatter',
        name: 'phase',
        text: phase_text,
        hovertemplate: '<b> %{text}</b><br> %{y:.2f}<extra></extra>'
    };

    const plot_readout_data = {
        x: readout_data_x,
        y: readout_data,
        xaxis: 'x4',
        yaxis: 'y4',
        type: 'scatter',
        name: 'readout',
        text: readout_text,
        hovertemplate: '<b> %{text}</b><br> %{y:.2f}<extra></extra>'
    };

    const plot_adc_data = {
        x: adc_data_x,
        y: adc_data,
        xaxis: 'x5',
        yaxis: 'y5',
        type: 'scatter',
        name: 'ADC',
        text: adc_text,
        hovertemplate: '<b> %{text}</b><br> %{y:.2f}<extra></extra>'
    };

    var stacked_plots = [plot_rf_data, plot_slice_data, plot_phase_data, plot_readout_data, plot_adc_data];

    var layout = {
        grid: {
            rows: 5,
            columns: 1,
            pattern: 'independent'
        },
        margin: {
            t: 20,
            b: 40,
            // r: 15,
            // l: 60
        },
        plot_bgcolor:"rgba(0,0,0,0.1)",
        paper_bgcolor:"rgba(0,0,0,0.6)",
        height: window.innerHeight,
        showlegend: false,
        xaxis1: {
            tickformat: "~",
            "showticklabels": true,
            "matches": "x5",
            tickfont : {
            color : 'rgba(255,255,255,0.9)',
            gridcolor: 'red'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
        },
        xaxis2: {
            tickformat: "~",
            "showticklabels": true,
            "matches": "x5",
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
        },
        xaxis3: {
            tickformat: "~",
            "showticklabels": true,
            "matches": "x5",
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
        },
        xaxis4: {
            tickformat: "~",
            "showticklabels": true,
            "matches": "x5",
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
        },
        xaxis5: {
            title: {
                text: "time (ms)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickformat: "~",
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
        },
        yaxis1: {
            title: {
                text: "RF (FA)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
            fixedrange: true,
        },
        yaxis2: {
            title: {
                text: "Slice (mT/m)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
            fixedrange: true,
        },
        yaxis3: {
            title: {
                text: "Phase (mT/m)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
            fixedrange: true,
        },
        yaxis4: {
            title: {
                text: "Readout (mT/m)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
            fixedrange: true,
        },
        yaxis5: {
            title: {
                text: "ADC (on/off)",
                font: {
                    family: 'Arial, sans-serif',
                    size: 12,
                    color: 'rgba(255,255,255,0.9)'
                }
            },
            tickfont : {
            color : 'rgba(255,255,255,0.9)'
            },
            "gridcolor": "rgba(255,255,255,0.05)",
            "zerolinecolor": "rgba(255,255,255,0.2)",
            fixedrange: true,
        },
        hovermode: "x",
    };

    const config = {
        scrollZoom: true,
        responsive: true,
        displaylogo: false,
    }

    Plotly.newPlot('chart1', stacked_plots, layout, config);
    const myPlot = document.getElementById('chart1');

    // If the size of window is changed, we update the layout!
    window.onresize = function() {
        var update = {
            "height": window.innerHeight,
            "width": $("#chart1").width(),
        }
        Plotly.relayout(myPlot, update);
    };

    // If more zoomed out than the initial zoom- reset it.
    myPlot.on('plotly_relayout',(e)=>{
        var zoom_level = e['xaxis.range[0]'];
        if (zoom_level < 0){
            var update = {
                'xaxis.autorange': true,
            };
            Plotly.relayout(myPlot, update);
        }
    })

    // If shift is pressed, we will show detailed object information.
    const default_hover_template = '<b> %{text}</b><br> %{y:.2f}<extra></extra>';
    myPlot.on('plotly_hover', function(data){
        if (shiftIsPressed) {
            let object_name = data.points[0].text;

            let object_data = objects[object_name];
            let object_data_string = "";
            for (const property in object_data) {
                object_data_string += `${property}: ${object_data[property]} <br>`;
              }
            let shift_hover_template = '<b>' + object_name + '</b><br><br><extra></extra>' +
                                        object_data_string;
            let update = {
                hovertemplate: shift_hover_template
            }
            Plotly.restyle(myPlot, update, [0,1,2,3,4])
        }
    })
     .on('plotly_unhover', function(){
        var update = {
            hovertemplate: default_hover_template
        }
        Plotly.restyle(myPlot, update, [0,1,2,3,4])
    });
}

// Evaluates an entry of the "equations" section, or throws an error saying why it cannot.
function evaluate_named_equation(data, name, counter_to_rep, where) {
    const equation = lookup(data, "equations", name, where)["equation"];
    const failed = `${where}: equation "${name}" (${equation}) could not be evaluated`;
    let value;
    try {
        value = evaluate_equation(equation, counter_to_rep, data["settings"] || {});
    } catch (e) {
        throw new Error(`${failed}: ${e.message}`);
    }
    if (!Number.isFinite(value)) {
        throw new Error(`${failed}: it does not give a number. Check its counters and settings.`);
    }
    return value;
}

function evaluate_equation(equation, counter_to_rep, settings) {
    // int() truncates towards zero, as in C
    const int = Math.trunc;

    // To replace ctr(1) with the current rep value.
    function ctr(counter_number) {
        return counter_to_rep[counter_number];
    }

    // To replace set(parameter) with parameter value from settings.
    function set(parameter) {
        if (parameter in settings) {
            return settings[parameter];
        } else {
            throw new Error(`parameter "${parameter}" is not in the settings`);
        }
    }

     // To add quotation marks around the parameter names in the equation.
     equation = equation.replace(/set\((\w+)\)/g, "set('$1')");

    // If existing, it will replace the substring.
    // We can add support for more functions accordingly.
    var newEquation = equation.replace("sin", "Math.sin");
    newEquation = newEquation.replace("cos", "Math.cos");
    newEquation = newEquation.replace("tan", "Math.tan");
    newEquation = newEquation.replace("cot", "Math.cot");
    newEquation = newEquation.replace("sec", "Math.sec");
    newEquation = newEquation.replace("csc", "Math.csc");
    newEquation = newEquation.replace("exp", "Math.exp");

    var val = eval(newEquation);

    return val;
}

var json_editor = null;

$(document).ready(function() {
    plot_sequence(JSON.parse(JSON.stringify(data)));

    // give the effect of empty plot on load
    let plot = document.getElementById('chart1');
    let layout = plot.layout;
    let empty_data = JSON.parse(JSON.stringify(plot.data));
    for (let i = 0; i < empty_data.length; i++) {
        empty_data[i].x = [];
        empty_data[i].y = [];
    }
    Plotly.react(plot, empty_data, layout);

    let content = {
        text: undefined,
        json: {}
    }
    json_editor = createJSONEditor({
        target: document.getElementById('jsonviewer'),
        props: {
            content,
            mainMenuBar: false,
            navigationBar: false,
            statusBar: false,
            readOnly: true,
        }
    });

    const fileInput = document.getElementById('formFile');
    fileInput.oninput = () => {
        const selectedFile = fileInput.files[0];
        var reader = new FileReader();
        reader.readAsText(selectedFile, "UTF-8");
        reader.onload = function(e) {
            let newData = parse_sdl(reader.result);
            if (load_sdl_file(newData)) {
                json_editor.set({text: undefined, json: newData});
                $("#fileViewerFileName").text("- " + selectedFile.name);
            }
        };
    }

    $("#view-file-btn").click(function () {
        json_editor.expand([], relativePath => relativePath.length < 2);
        $('#fileViewerModal').modal('toggle');
    });

    $('#flexSwitchCheckChecked').click(function(){
        let current_theme = document.documentElement.getAttribute('data-bs-theme');
        if (current_theme == "light") {
            update_theme("dark");
        } else {
            update_theme("light");
        }
    });
});

// Check whether shift button is pressed
$(document).keydown(function(event) {
    if (event.which == "16") {
        shiftIsPressed = true;
    }
});
$(document).keyup(function() {
    shiftIsPressed = false;
});
var shiftIsPressed = false;

var popover = new bootstrap.Popover(document.querySelector('.shortcuts-popover'), {
    container: 'body',
    html: true,
    content: $('[data-name="popover-content"]')
});

function update_theme(toTheme) {
    if (toTheme == "light") {
        document.documentElement.setAttribute('data-bs-theme','light');
        $('input[type="checkbox"]').attr("checked", false);
        $(".btn-secondary").each(function(){
            $(this).removeClass("btn-secondary");
            $(this).addClass("btn-light");
        });
        $("body").css('background', "#f8fafc");
        toggle_plot_color(true);
        $("#plot-col").css({'background': "#ffffff", 'border-left': "1px solid #dfe2e6", 'border-right': "1px solid #dfe2e6"});
        $("#mtrk-logo").hide();
        $("#mtrk-logo-dark").show();
        $("#mtrk-logo").removeClass("d-inline-block");
        $("#mtrk-logo-dark").addClass("d-inline-block");
    }
    else {
        document.documentElement.setAttribute('data-bs-theme','dark');
        $('input[type="checkbox"]').attr("checked", true);
        $(".btn-light").each(function(){
            $(this).removeClass("btn-light");
            $(this).addClass("btn-secondary");
        });
        $("body").css('background', "var(--bs-body-bg)");
        toggle_plot_color(false);
        $("#plot-col").css({'background': "var(--bs-body-bg)", "border-left": "1px solid #34373b", "border-right": "1px solid #34373b"});
        $("#mtrk-logo").show();
        $("#mtrk-logo-dark").hide();
        $("#mtrk-logo-dark").removeClass("d-inline-block");
        $("#mtrk-logo").addClass("d-inline-block");
    }
}

function toggle_plot_color(isDark) {
    if (isDark) {
        var update = {
            "plot_bgcolor":"rgba(255,255,255,0.1)",
            "paper_bgcolor":"rgba(255,255,255,0.1)",
            "title.font.color": 'rgba(0,0,0,0.9)'
        }
        for (let i = 0; i <= 5; i++) {
            let xaxis_number = i;
            if (i == 0) {
                xaxis_number = "";
            }
            update[`xaxis${xaxis_number}.title.font.color`] = "rgba(0,0,0,0.9)";
            update[`xaxis${xaxis_number}.tickfont.color`] = "rgba(0,0,0,0.9)";
            update[`xaxis${xaxis_number}.gridcolor`] = "rgba(0,0,0,0.05)";
            update[`xaxis${xaxis_number}.zerolinecolor`] = "rgba(0,0,0,0.2)";
            update[`yaxis${xaxis_number}.title.font.color`] = "rgba(0,0,0,0.9)";
            update[`yaxis${xaxis_number}.tickfont.color`] = "rgba(0,0,0,0.9)";
            update[`yaxis${xaxis_number}.gridcolor`] = "rgba(0,0,0,0.05)";
            update[`yaxis${xaxis_number}.zerolinecolor`] = "rgba(0,0,0,0.2)";
        }
    } else {
        var update = {
            "plot_bgcolor":"rgba(0,0,0,0.1)",
            "paper_bgcolor":"rgba(0,0,0,0.6)",
            "title.font.color": 'rgba(255,255,255,0.9)'
        }
        for (let i = 0; i <= 5; i++) {
            let xaxis_number = i;
            if (i == 0) {
                xaxis_number = "";
            }
            update[`xaxis${xaxis_number}.title.font.color`] = "rgba(255,255,255,0.9)";
            update[`xaxis${xaxis_number}.tickfont.color`] = "rgba(255,255,255,0.9)";
            update[`xaxis${xaxis_number}.gridcolor`] = "rgba(255,255,255,0.05)";
            update[`xaxis${xaxis_number}.zerolinecolor`] = "rgba(255,255,255,0.2)";
            update[`yaxis${xaxis_number}.title.font.color`] = "rgba(255,255,255,0.9)";
            update[`yaxis${xaxis_number}.tickfont.color`] = "rgba(255,255,255,0.9)";
            update[`yaxis${xaxis_number}.gridcolor`] = "rgba(255,255,255,0.05)";
            update[`yaxis${xaxis_number}.zerolinecolor`] = "rgba(255,255,255,0.2)";
        }
    }
    Plotly.relayout("chart1", update);
}

function show_load_error(message) {
    $("#alert").text("Could not display this file. " + message).show();
}

// Returns the parsed file, or null after showing why it is not valid JSON.
function parse_sdl(text) {
    $("#alert").hide();
    try {
        return JSON.parse(text);
    } catch (e) {
        console.log(e);
        show_load_error("It is not valid JSON: " + e.message);
        return null;
    }
}

function load_sdl_file(sdl_data) {
    $("#alert").hide();
    $("#dummy-file-alert").hide();
    $("#output-sdl-alert").hide();
    if (sdl_data === null) return false;
    try {
        plot_sequence(sdl_data);
        if (document.documentElement.getAttribute('data-bs-theme') == 'dark') {
            toggle_plot_color(false);
        }
        else {
            toggle_plot_color(true);
        }
    } catch (e) {
        console.log(e);
        show_load_error(e.message);
        return false;
    }
    return true;
}

window.addEventListener('load', function() {
    var loader = document.getElementById('loader');
    loader.style.opacity = '0'; // Fade out loader
    setTimeout(function() {
        loader.style.display = 'none'; // Hide loader
    }, 500); // Wait for fade-out effect to complete
});

// var designer_url = 'http://127.0.0.1:5010';
window.addEventListener('message', (event) => {
    if (event.origin.startsWith('http://127.0.0.1')) {
        let received_sdl = parse_sdl(event.data);
        if (load_sdl_file(received_sdl)) {
            $("#output-sdl-alert").show();
            json_editor.set({text: undefined, json: received_sdl});
            $("#fileViewerFileName").text("- " + "output_sdl_file.mtrk");
        }
    }
});