/* Test of the C library (src/apps/ectophys.h), in plain C: a run of the default frog from an
 * environment CSV, written as the command-line program writes its output, so that the two can
 * be compared byte for byte; then the errors, the life cycle, the parameter table and a call
 * ended after an error. Built with the sanitizers by ./build.sh library_test, which also runs
 * it and compares its CSV with bin/ectophys's:
 *   bin/library_test ENVIRONMENT_CSV OUTPUT_CSV */

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "../src/apps/ectophys.h"

static int failures = 0;

static void expect(int condition, const char *what)
{
    if (!condition)
    {
        fprintf(stderr, "FAILED: %s\n", what);
        ++failures;
    }
}

/* the columns of a CSV file of numbers (names in quotes or not; NA = NaN), given to the call */
static int give_csv(EctophysCall *call, const char *path)
{
    FILE *file = fopen(path, "rb");
    if (!file)
    {
        return 0;
    }
    fseek(file, 0, SEEK_END);
    const long size = ftell(file);
    fseek(file, 0, SEEK_SET);
    char *text = malloc((size_t)size + 1);
    const size_t read = fread(text, 1, (size_t)size, file);
    fclose(file);
    if (read != (size_t)size)
    {
        free(text);
        return 0;
    }
    text[size] = 0;
    /* the names */
    char *names[64];
    int columns = 0;
    char *at = text;
    while (*at && *at != '\n')
    {
        char *start = at;
        while (*at && *at != ',' && *at != '\n')
        {
            ++at;
        }
        const char end = *at;
        *at = 0;
        if (*start == '"')
        {
            ++start;
            start[strlen(start) - 1] = 0;
        }
        names[columns++] = start;
        if (end)
        {
            ++at; /* past the comma, or the end of the line */
        }
        if (end != ',')
        {
            break;
        }
    }
    /* the values, row after row, into one array per column */
    uint64_t rows = 0, capacity = 1024;
    double *values[64];
    for (int j = 0; j < columns; ++j)
    {
        values[j] = malloc(capacity * sizeof(double));
    }
    while (*at)
    {
        if (rows == capacity)
        {
            capacity *= 2;
            for (int j = 0; j < columns; ++j)
            {
                values[j] = realloc(values[j], capacity * sizeof(double));
            }
        }
        for (int j = 0; j < columns; ++j)
        {
            char *end = at;
            values[j][rows] = strncmp(at, "NA", 2) == 0 ? (end = at + 2, NAN) : strtod(at, &end);
            at = end;
            if (*at == ',')
            {
                ++at;
            }
        }
        while (*at == '\r' || *at == '\n')
        {
            ++at;
        }
        ++rows;
    }
    for (int j = 0; j < columns; ++j)
    {
        ectophys_environment_column(call, names[j], values[j], rows);
        free(values[j]);
    }
    free(text);
    return 1;
}

/* the result as the command line writes it: a header, numbers with 10 significant digits,
 * texts as they are, NA */
static int write_csv(const EctophysCall *call, const char *path)
{
    FILE *file = fopen(path, "wb");
    if (!file)
    {
        return 0;
    }
    const uint64_t columns = ectophys_result_columns(call), rows = ectophys_result_rows(call);
    double *table = malloc(columns * rows * sizeof(double));
    for (uint64_t j = 0; j < columns; ++j)
    {
        ectophys_result_numbers(call, j, table + j * rows);
        fprintf(file, "%s%s", j ? "," : "", ectophys_result_name(call, j));
    }
    fprintf(file, "\n");
    for (uint64_t i = 0; i < rows; ++i)
    {
        for (uint64_t j = 0; j < columns; ++j)
        {
            const double value = table[j * rows + i];
            if (j)
            {
                fprintf(file, ",");
            }
            if (ectophys_result_is_text(call, j))
            {
                const char *text = ectophys_result_text(call, j, i);
                fprintf(file, "%s", text ? text : "NA");
            }
            else if (isnan(value))
            {
                fprintf(file, "NA");
            }
            else
            {
                fprintf(file, "%.10g", value);
            }
        }
        fprintf(file, "\n");
    }
    free(table);
    fclose(file);
    return 1;
}

int main(int argc, char **argv)
{
    if (argc != 3)
    {
        fprintf(stderr, "usage: library_test ENVIRONMENT_CSV OUTPUT_CSV\n");
        return 2;
    }

    /* a run, written for comparison with the command line's */
    EctophysCall *call = ectophys_begin();
    expect(give_csv(call, argv[1]), "the environment file is read");
    expect(ectophys_run(call) == 0, "a run of the default frog");
    expect(strcmp(ectophys_error(call), "") == 0, "no error after a run");
    expect(ectophys_result_rows(call) > 0 && ectophys_result_columns(call) > 0, "a run has rows and columns");
    expect(ectophys_result_info_count(call) > 0 && strcmp(ectophys_result_info_name(call, 0), "mode") == 0,
           "the run information starts with the mode");
    expect(ectophys_result_is_text(call, 0) && strcmp(ectophys_result_name(call, 0), "date") == 0,
           "the first column is the date, a text");
    expect(write_csv(call, argv[2]), "the output file is written");
    ectophys_end(call);

    /* many runs at once: each keeps its own result or error */
    EctophysCall *calls[3] = {ectophys_begin(), ectophys_begin(), ectophys_begin()};
    give_csv(calls[0], argv[1]);
    ectophys_parameter(calls[1], "standard_mass_g", "-1");
    give_csv(calls[1], argv[1]);
    give_csv(calls[2], argv[1]);
    ectophys_parameter(calls[2], "standard_mass_g", "8");
    expect(ectophys_run_calls(calls, 3, 2) == 1, "of three runs on two threads, one fails");
    expect(ectophys_result_rows(calls[0]) > 0 && ectophys_result_rows(calls[2]) > 0, "the others have their results");
    expect(strcmp(ectophys_error(calls[1]), "") != 0 && strcmp(ectophys_error(calls[0]), "") == 0,
           "the error is the failed run's only");
    for (int i = 0; i < 3; ++i)
    {
        ectophys_end(calls[i]);
    }

    /* an error is kept, every later function does nothing, and the call ends without a leak */
    call = ectophys_begin();
    const char *const given_names[] = {"standard_mass_g", "skin_wet_fraction"};
    expect(ectophys_check_values(call, "animal_parameters", given_names, 2, "model_parameters()") == 0,
           "names of their group are accepted");
    ectophys_end(call);
    call = ectophys_begin();
    expect(ectophys_check_values(call, "settings", given_names, 2, "model_settings()") == 1,
           "an unknown group is an error");
    expect(strstr(ectophys_error(call), "group must be animal_parameters, run_settings or environment_conditions") != 0,
           "its message");
    ectophys_end(call);
    call = ectophys_begin();
    expect(ectophys_parameter(call, "no_such_parameter", "1") == 1, "an unknown parameter is an error");
    expect(strcmp(ectophys_error(call),
                  "unknown name no_such_parameter; see model_values() (or ectophys --defaults)") == 0,
           "its message");
    expect(ectophys_parameter(call, "standard_mass_g", "8") == 1, "a call that failed does nothing more");
    expect(ectophys_run(call) == 1, "nor runs");
    expect(strcmp(ectophys_error(call),
                  "unknown name no_such_parameter; see model_values() (or ectophys --defaults)") == 0,
           "the first error stays");
    ectophys_end(call);

    call = ectophys_begin();
    expect(ectophys_run(call) == 1 && strcmp(ectophys_error(call), "a run needs an environment or a microclimate") == 0,
           "a run with nothing to run in");
    ectophys_end(call);

    call = ectophys_begin();
    expect(ectophys_parameter(call, "shape", "cube") == 1 &&
               strcmp(ectophys_error(call), "shape must be allometric, cylinder or ellipsoid") == 0,
           "a keyword is checked where it is read");
    ectophys_end(call);

    /* the life cycle */
    call = ectophys_begin();
    expect(ectophys_period_parameter(call, "standard_mass_g", "8") == 1 &&
               strcmp(ectophys_error(call), "life cycle: no period given yet (ectophys_period)") == 0,
           "a period's parameter before any period");
    ectophys_end(call);
    call = ectophys_begin();
    expect(ectophys_stage_parameter(call, "pupa", "standard_mass_g", "8") == 1 &&
               strcmp(ectophys_error(call), "stage must be embryo, larva, juvenile or adult") == 0,
           "an unknown stage");
    ectophys_end(call);

    /* the microclimate is checked when it is used */
    call = ectophys_begin();
    const double one = 1.0;
    expect(ectophys_microclimate(call, "elevation_m", &one, 1, 1) == 0, "a number of the microclimate");
    expect(ectophys_microclimate(call, "elevation_m", &one, 1, 1) == 1 &&
               strcmp(ectophys_error(call), "microclimate: elevation_m given twice") == 0,
           "a value given twice");
    ectophys_end(call);
    call = ectophys_begin();
    expect(ectophys_microclimate(call, "no_such_value", &one, 1, 1) == 1 &&
               strncmp(ectophys_error(call), "microclimate: unknown value no_such_value", 41) == 0,
           "an unknown name is refused");
    ectophys_end(call);
    call = ectophys_begin();
    ectophys_microclimate(call, "elevation_m", &one, 1, 1);
    expect(ectophys_run(call) == 1 &&
               strcmp(ectophys_error(call), "microclimate: ground_reflectivity needs one number") == 0,
           "a microclimate without its numbers");
    ectophys_end(call);

    /* the parameter table: texts, eight columns */
    call = ectophys_begin();
    expect(ectophys_parameter_table(call) == 0, "the parameter table");
    expect(ectophys_result_columns(call) == 8 && ectophys_result_is_text(call, 0) &&
               strcmp(ectophys_result_name(call, 6), "allowed") == 0 &&
               strcmp(ectophys_result_name(call, 7), "description") == 0 && ectophys_result_rows(call) > 100,
           "its columns");
    expect(strcmp(ectophys_result_text(call, 1, 0), "") != 0, "its kinds are given");
    /* a geometry after it replaces the result */
    const double masses[] = {2, 8, 60};
    expect(ectophys_body_geometry(call, masses, 3) == 0 && ectophys_result_rows(call) == 3 &&
               !ectophys_result_is_text(call, 0),
           "the geometry of three masses");
    double mass_column[3];
    ectophys_result_numbers(call, 0, mass_column);
    expect(mass_column[0] == 2 && mass_column[2] == 60, "the masses come back");
    ectophys_end(call);
    ectophys_end(0); /* nothing to end */

    if (failures)
    {
        fprintf(stderr, "%d failed\n", failures);
        return 1;
    }
    printf("library: all checks passed\n");
    return 0;
}
