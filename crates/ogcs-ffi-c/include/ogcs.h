/* SPDX-License-Identifier: MIT */
/* OGCS — Open Geometry Constraint Solver */
/*
 * Крейт  : ogcs-ffi-c (уровень 8)
 * Файл   : include/ogcs.h
 * Назначение: заголовок C ABI; соответствует экспортируемым символам крейта.
 * Purpose   : C ABI header; matches the crate's exported symbols.
 *
 * Математика: MATH.md §1 (единицы и допуски), §20 (TAU_LINEAR по умолчанию)
 * Зависимости: только нижележащие уровни (см. ARCHITECTURE.md §3)
 *
 * Заголовок поддерживается вручную: в дереве модуля нет build.rs, поэтому
 * cbindgen объявлен build-зависимостью и запускается человеком:
 *   cbindgen --crate ogcs-ffi-c --output include/ogcs.h
 * The header is maintained manually: the module tree has no build.rs, so cbindgen is
 * declared as a build-dependency and is run by a human:
 *   cbindgen --crate ogcs-ffi-c --output include/ogcs.h
 *
 * Правила владения / Ownership rules:
 *   - OgcsSession создаётся ogcs_session_new и освобождается ogcs_session_free.
 *     OgcsSession is created by ogcs_session_new and released by ogcs_session_free.
 *   - Дескриптор 0 недействителен. / Handle 0 is invalid.
 *   - Указатель ogcs_last_error_message действителен до следующей ошибки в том же
 *     потоке и не освобождается вызывающим.
 *     The ogcs_last_error_message pointer is valid until the next error in the same
 *     thread and must not be freed by the caller.
 *   - Ни одна функция не выбрасывает исключений и не пропускает панику.
 *     No function throws exceptions or lets a panic escape.
 */

#ifndef OGCS_H
#define OGCS_H

#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

/* Коды ошибок / Error codes (значения фиксированы ABI / values fixed by the ABI). */
enum OgcsErrorCode {
  OGCS_OK = 0,             /* успех / success */
  OGCS_INVALID_MODEL = 1,  /* некорректная модель или вход / invalid model or input */
  OGCS_NUMERICAL = 2,      /* численный отказ / numerical failure */
  OGCS_TIMEOUT = 3,        /* бюджет исчерпан или отмена / budget exhausted or cancel */
  OGCS_PANIC = 99          /* перехваченная паника / a caught panic */
};

/* Профили / Profiles (порядок как в ogcs_solver::Profile / order as in Profile). */
#define OGCS_PROFILE_INTERACTIVE 0
#define OGCS_PROFILE_PRECISE 1
#define OGCS_PROFILE_ROBUST 2

/* Статусы результата / Result statuses. */
#define OGCS_STATUS_SOLVED 0
#define OGCS_STATUS_PARTIAL 1
#define OGCS_STATUS_TIMEOUT 2
#define OGCS_STATUS_FAILED 3

/* Допуск по умолчанию / Default tolerance: MATH.md §20, TAU_LINEAR. */
#define OGCS_DEFAULT_LINEAR_TOL 1e-10

/* Непрозрачная сессия / Opaque session. */
typedef struct OgcsSession OgcsSession;

/* Конфигурация / Configuration.
 * threads: 0 трактуется как 1 / 0 is treated as 1.
 * linear_tol: относительный допуск τ_lin, абсолютный = τ_lin · масштаб модели.
 * linear_tol: relative tolerance τ_lin, absolute = τ_lin · model scale. */
typedef struct OgcsConfig {
  uint32_t threads;
  uint8_t profile;
  double linear_tol;
} OgcsConfig;

/* Результат / Result.
 * max_residual — немасштабированная невязка в единицах длины модели.
 * max_residual is the unscaled residual in model length units.
 * dof = -1 означает «неизвестно» / dof = -1 means "unknown". */
typedef struct OgcsResult {
  int32_t status;
  int32_t dof;
  double max_residual;
} OgcsResult;

/* Создать сессию; NULL при ошибке / Create a session; NULL on error. */
OgcsSession *ogcs_session_new(const OgcsConfig *cfg);

/* Добавить точку; 0 при ошибке / Add a point; 0 on error. */
uint64_t ogcs_add_point(OgcsSession *s, double x, double y);

/* Добавить расстояние; 0 при ошибке / Add a distance; 0 on error. */
uint64_t ogcs_add_distance(OgcsSession *s, uint64_t a, uint64_t b, double d);

/* Решить; код OgcsErrorCode, out не меняется при ошибке.
 * Solve; an OgcsErrorCode, out is unchanged on error. */
int32_t ogcs_solve(OgcsSession *s, OgcsResult *out);

/* Шаг перетаскивания; код OgcsErrorCode / Dragging step; an OgcsErrorCode. */
int32_t ogcs_drag_update(OgcsSession *s, double x, double y);

/* Освободить сессию; NULL допустим / Release a session; NULL is allowed. */
void ogcs_session_free(OgcsSession *s);

/* Текст последней ошибки потока; не освобождать.
 * The thread's last-error text; do not free. */
const char *ogcs_last_error_message(void);

#ifdef __cplusplus
} /* extern "C" */
#endif

#endif /* OGCS_H */
