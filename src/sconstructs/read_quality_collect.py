import os

Import('*')

try:
    env = env_read_quality_stats.Clone()
except NameError:
    vars = Variables('vars.py')
    vars.Add('SAMPLES', '', '')
    vars.Add('FASTQC_HTMLS', '', '')
    env = Environment(variables = vars, ENV = os.environ)
 
    Help(vars.GenerateHelpText(env))
 
    SAMPLES = env['SAMPLES']
    fastqc_html_files = env['FASTQC_HTML_FILES'].split(',')
 
copied_fastqc = []
#for source in fastqc_html_files:
for source in env['FASTQC_HTMLS']:
    ## FastQC reports are in samples/<sample>/read_quality_stats/: match
    ## the sample directory exactly (a substring match paired e.g. sample
    ## 'S1' also with 'samples/XS1/...')
    report_sample = os.path.basename(os.path.dirname(os.path.dirname(source.path)))
    for sample in env['SAMPLES']:
        if sample == report_sample:
            copied = env.Command(sample + '_$SOURCE.file', source, "cp $SOURCE $TARGET")
            copied_fastqc.append(copied)

Return('copied_fastqc')

