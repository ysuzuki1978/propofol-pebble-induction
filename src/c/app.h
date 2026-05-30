/*
 * app.h — shared application state and window navigation.
 */
#ifndef APP_H
#define APP_H

#include "pk_model.h"

/*
 * Patient input shared across windows. Bolus is stored in tenths of a
 * milligram (bolus_x10) so it shares the remimazolam app's persistence layout;
 * the propofol form edits it in whole mg. mg = bolus_x10 / 10.0.
 */
typedef struct {
    int age;        /* years        [1..100]  (Eleveld supports paediatric) */
    int weight;     /* kg           [3..200] */
    int height;     /* cm           [70..220] */
    int sex;        /* PK_SEX_MALE  | PK_SEX_FEMALE */
    int opioid;     /* PK_OPIOID_NO | PK_OPIOID_YES (opioid co-administration) */
    int bolus_x10;  /* 0.1 mg units [100..2000] -> 10..200 mg */
} PatientInput;

/* Single shared instance (defined in main.c). */
extern PatientInput g_input;

/* Persisted across app launches via persist storage. */
void app_load_input(void);
void app_save_input(void);

/* Window navigation. */
void input_window_push(void);   /* patient/bolus entry form */
void run_window_push(void);     /* real-time Ce display + LOC record */

#endif /* APP_H */
