include { REPORT_SCHEMA } from '../../../modules/local/report_schema/main'

workflow REPORT_EXPORT {
    take:
    legacy_csv

    main:
    if (params.report_schema in ['v2', 'both']) {
        REPORT_SCHEMA(legacy_csv, file("$projectDir/bin/report_schema.py", checkIfExists: true), params.file)
    }

    emit:
    primary = params.report_schema == 'v2' ? REPORT_SCHEMA.out.report : legacy_csv
}
