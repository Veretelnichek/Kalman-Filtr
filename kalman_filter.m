clear all; 
close all; 
clc;

% Временные параметры
dt = 0.1;           % Шаг дискретизации (сек)
T = 10;             % Общее время моделирования (сек)
N = floor(T/dt);    % Количество шагов

fprintf('1. Задаем параметры системы...\n');
fprintf('   dt = %.2f сек\n', dt);
fprintf('   Время моделирования T = %.1f сек\n', T);
fprintf('   Количество шагов N = %d\n\n', N);

% Матрицы системы (модель постоянной скорости)
% x = [position; velocity]
F = [1 dt; 0 1];    % Матрица состояния
B = [0; 0];         % Матрица управления (нет управления)
H = [1 0];          % Матрица измерений (измеряем только положение)
u = 0;              % Управляющее воздействие

% Ковариационные матрицы шумов
Q = [0.01 0; 0 0.1];    % Ковариация шума процесса
R = 1.0;                % Ковариация шума измерений

% Выводим матрицы системы
fprintf('   Матрица состояния F:\n');
disp(F);
fprintf('   Матрица измерений H:\n');
disp(H);
fprintf('   Ковариация шума процесса Q:\n');
disp(Q);
fprintf('   Ковариация шума измерений R = %.2f\n\n', R);

fprintf('2. Генерируем исходные данные...\n');

% Истинное состояние (генерируем траекторию)
true_state = zeros(2, N);
true_state(:,1) = [0; 1]; % Начальное положение=0, скорость=1 м/с

fprintf('   Начальное состояние: position = %.1f м, velocity = %.1f м/с\n', ...
    true_state(1,1), true_state(2,1));

% Генерация траектории
for k = 2:N
    % Истинная динамика (простая модель с небольшим случайным ускорением)
    true_state(:,k) = F * true_state(:,k-1) + sqrt(Q) * randn(2,1)*0.1;
end

fprintf('   Конечное истинное состояние: position = %.2f м, velocity = %.2f м/с\n', ...
    true_state(1,end), true_state(2,end));

% Генерация измерений с шумом
measurements = H * true_state + sqrt(R) * randn(1, N);

% Выводим статистику измерений
fprintf('   Статистика измерений:\n');
fprintf('     Min = %.2f м, Max = %.2f м, Mean = %.2f м, Std = %.2f м\n\n', ...
    min(measurements), max(measurements), mean(measurements), std(measurements));

fprintf('3. Настраиваем фильтр Калмана...\n');

% Начальные оценки
x_est = [0; 0.5];       % Начальная оценка состояния
P_est = [1 0; 0 1];     % Начальная ковариационная матрица ошибки

fprintf('   Начальная оценка состояния: position = %.1f м, velocity = %.1f м/с\n', ...
    x_est(1), x_est(2));
fprintf('   Начальная ковариационная матрица P:\n');
disp(P_est);

% Массивы для хранения результатов
x_est_history = zeros(2, N);
P_est_history = zeros(2, 2, N);
innovation_history = zeros(1, N);
K_history = zeros(2, N);  % Сохраняем коэффициенты Калмана

fprintf('\n4. Запускаем фильтрацию...\n');
fprintf('   Шаг: ');
step_display = floor(N/10);  % Показываем каждые 10%

for k = 1:N
    % Отображение прогресса
    if mod(k, step_display) == 0
        fprintf('%d%% ', round(k/N*100));
    end
    
    % Прогноз состояния
    x_pred = F * x_est + B * u;
    
    % Прогноз ковариации
    P_pred = F * P_est * F' + Q;

    % Инновация (невязка)
    y = measurements(k) - H * x_pred;
    
    % Ковариация инновации
    S = H * P_pred * H' + R;
    
    % Коэффициент усиления Калмана
    K = P_pred * H' / S;
    
    % Коррекция оценки
    x_est = x_pred + K * y;
    
    % Коррекция ковариации (устойчивая форма Джозефа)
    I = eye(size(P_pred));
    P_est = (I - K * H) * P_pred * (I - K * H)' + K * R * K';
    
    % Сохраняем результаты
    x_est_history(:, k) = x_est;
    P_est_history(:, :, k) = P_est;
    innovation_history(k) = y;
    K_history(:, k) = K;
    
    % Выводим детали на первых 3 шагах для примера
    if k <= 3
        fprintf('\n\n   Шаг %d:\n', k);
        fprintf('     Измерение: z = %.3f м\n', measurements(k));
        fprintf('     Прогноз: x_pred = [%.3f; %.3f]\n', x_pred(1), x_pred(2));
        fprintf('     Инновация: y = %.3f\n', y);
        fprintf('     Усиление Калмана: K = [%.3f; %.3f]\n', K(1), K(2));
        fprintf('     Коррекция: x_est = [%.3f; %.3f]\n', x_est(1), x_est(2));
    end
end

fprintf('\n\n   Фильтрация завершена!\n');
fprintf('   Финальная оценка: position = %.3f м, velocity = %.3f м/с\n', ...
    x_est(1), x_est(2));
fprintf('   Истинное значение: position = %.3f м, velocity = %.3f м/с\n', ...
    true_state(1,end), true_state(2,end));

fprintf('\n5. Анализ работы фильтра...\n');

% Коэффициент Калмана в процессе
fprintf('   Коэффициент Калмана:\n');
fprintf('     Начало: K = [%.4f; %.4f]\n', K_history(1,1), K_history(2,1));
fprintf('     Конец:  K = [%.4f; %.4f]\n', K_history(1,end), K_history(2,end));
fprintf('     Среднее: K = [%.4f; %.4f]\n', mean(K_history(1,:)), mean(K_history(2,:)));

% Ковариация в процессе
P_start = P_est_history(:,:,1);
P_end = P_est_history(:,:,end);
fprintf('\n   Ковариационная матрица P:\n');
fprintf('     Начальная P:\n');
disp(P_start);
fprintf('     Конечная P:\n');
disp(P_end);

fprintf('\n6. Строим графики...\n');

figure('Position', [100 100 1400 900], 'Name', 'Результаты фильтра Калмана');

% График 1: Положение
subplot(3, 2, 1);
hold on; grid on;
plot((1:N)*dt, true_state(1,:), 'b-', 'LineWidth', 2, 'DisplayName', 'Истинное положение');
plot((1:N)*dt, measurements, 'r.', 'MarkerSize', 8, 'DisplayName', 'Измерения');
plot((1:N)*dt, x_est_history(1,:), 'g-', 'LineWidth', 2, 'DisplayName', 'Оценка фильтра');
xlabel('Время, с');
ylabel('Положение, м');
title('Сравнение истинного положения и оценки');
legend('Location', 'best');
hold off;

% График 2: Скорость
subplot(3, 2, 2);
hold on; grid on;
plot((1:N)*dt, true_state(2,:), 'b-', 'LineWidth', 2, 'DisplayName', 'Истинная скорость');
plot((1:N)*dt, x_est_history(2,:), 'g-', 'LineWidth', 2, 'DisplayName', 'Оценка скорости');
xlabel('Время, с');
ylabel('Скорость, м/с');
title('Сравнение истинной скорости и оценки');
legend('Location', 'best');
hold off;

% График 3: Ошибка оценки положения
subplot(3, 2, 3);
error_position = true_state(1,:) - x_est_history(1,:);
plot((1:N)*dt, error_position, 'k-', 'LineWidth', 1.5);
hold on; grid on;
% Добавляем доверительный интервал ±3σ
sigma_position = squeeze(sqrt(P_est_history(1,1,:)))';
plot((1:N)*dt, 3*sigma_position, 'r--', 'DisplayName', '+3σ');
plot((1:N)*dt, -3*sigma_position, 'r--', 'DisplayName', '-3σ');
xlabel('Время, с');
ylabel('Ошибка, м');
title('Ошибка оценки положения с доверительным интервалом');
legend('Ошибка', '+3σ', '-3σ', 'Location', 'best');
hold off;

% График 4: Инновации (невязки)
subplot(3, 2, 4);
plot((1:N)*dt, innovation_history, 'b-', 'LineWidth', 1.5);
hold on; grid on;
% Вычисляем S для каждого шага для границ
S_values = zeros(1,N);
for k = 1:N
    P_pred_tmp = F * P_est_history(:,:,max(1,k-1)) * F' + Q;
    S_values(k) = H * P_pred_tmp * H' + R;
end
plot((1:N)*dt, 3*sqrt(S_values), 'r--', 'DisplayName', '+3σ');
plot((1:N)*dt, -3*sqrt(S_values), 'r--', 'DisplayName', '-3σ');
xlabel('Время, с');
ylabel('Инновация');
title('Инновации (разность измерений и прогноза)');
legend('Инновации', '+3σ', '-3σ', 'Location', 'best');
hold off;

% График 5: Коэффициент Калмана
subplot(3, 2, 5);
plot((1:N)*dt, K_history(1,:), 'b-', 'LineWidth', 2, 'DisplayName', 'K(1) - для положения');
hold on; grid on;
plot((1:N)*dt, K_history(2,:), 'r-', 'LineWidth', 2, 'DisplayName', 'K(2) - для скорости');
xlabel('Время, с');
ylabel('Коэффициент Калмана');
title('Эволюция коэффициента Калмана');
legend('Location', 'best');
hold off;

% График 6: Диагональные элементы P (дисперсии)
subplot(3, 2, 6);
plot((1:N)*dt, squeeze(P_est_history(1,1,:)), 'b-', 'LineWidth', 2, 'DisplayName', 'P(1,1) - дисперсия положения');
hold on; grid on;
plot((1:N)*dt, squeeze(P_est_history(2,2,:)), 'r-', 'LineWidth', 2, 'DisplayName', 'P(2,2) - дисперсия скорости');
xlabel('Время, с');
ylabel('Дисперсия');
title('Эволюция дисперсий ошибок оценки');
legend('Location', 'best');
hold off;

fprintf('\n7. Детальный статистический анализ...\n\n');

% Вычисляем статистики ошибок
error_velocity = true_state(2,:) - x_est_history(2,:);

RMSE_position = sqrt(mean(error_position.^2));
RMSE_velocity = sqrt(mean(error_velocity.^2));
MAE_position = mean(abs(error_position));
MAE_velocity = mean(abs(error_velocity));

fprintf('Статистика ошибок оценки:\n');
fprintf('  Положение:\n');
fprintf('    RMSE = %.4f м\n', RMSE_position);
fprintf('    MAE  = %.4f м\n', MAE_position);
fprintf('    Max  = %.4f м\n', max(abs(error_position)));
fprintf('  Скорость:\n');
fprintf('    RMSE = %.4f м/с\n', RMSE_velocity);
fprintf('    MAE  = %.4f м/с\n', MAE_velocity);
fprintf('    Max  = %.4f м/с\n\n', max(abs(error_velocity)));

% Анализ инноваций
innov_mean = mean(innovation_history);
innov_std = std(innovation_history);
innov_abs_mean = mean(abs(innovation_history));

fprintf('Статистика инноваций:\n');
fprintf('  Среднее = %.4f (должно быть ~0)\n', innov_mean);
fprintf('  Std     = %.4f\n', innov_std);
fprintf('  Среднее |innov| = %.4f\n', innov_abs_mean);

% Проверка на нормальность инноваций
within_1sigma = sum(abs(innovation_history) <= 1*innov_std)/N*100;
within_2sigma = sum(abs(innovation_history) <= 2*innov_std)/N*100;
within_3sigma = sum(abs(innovation_history) <= 3*innov_std)/N*100;

fprintf('\nРаспределение инноваций:\n');
fprintf('  В пределах ±1σ: %.1f%% (теория: ~68.3%%)\n', within_1sigma);
fprintf('  В пределах ±2σ: %.1f%% (теория: ~95.5%%)\n', within_2sigma);
fprintf('  В пределах ±3σ: %.1f%% (теория: ~99.7%%)\n', within_3sigma);

% Проверка корреляции инноваций
innov_autocorr = xcorr(innovation_history, 5, 'coeff');
max_autocorr = max(abs(innov_autocorr(6:end))); % Исключаем нулевой лаг
fprintf('\nАвтокорреляция инноваций (макс при лагах 1-5): %.4f\n', max_autocorr);
fprintf('  (должно быть мало, оптимально < 0.1)\n');

fprintf('\n8. Сравнение с простым скользящим средним...\n');

% Простой фильтр скользящего среднего
window_size = 5;
simple_filter = zeros(1, N);
for k = 1:N
    start_idx = max(1, k - window_size + 1);
    simple_filter(k) = mean(measurements(start_idx:k));
end

% Ошибки простого фильтра
error_simple = true_state(1,:) - simple_filter;
RMSE_simple = sqrt(mean(error_simple.^2));

fprintf('  RMSE фильтра Калмана: %.4f м\n', RMSE_position);
fprintf('  RMSE скользящего среднего (окно=%d): %.4f м\n', window_size, RMSE_simple);
fprintf('  Улучшение: %.1f%%\n', (RMSE_simple - RMSE_position)/RMSE_simple*100);

fprintf('\n9. Дополнительный анализ ковариаций...\n');

% Конечные значения
fprintf('  Конечная матрица P:\n');
disp(P_est);
fprintf('  Собственные значения конечной P:\n');
eigenvals = eig(P_est);
disp(eigenvals');

% Отношение сигнал/шум
SNR_position = var(true_state(1,:)) / R;
fprintf('  Отношение сигнал/шум (по положению): %.2f дБ\n', 10*log10(SNR_position));

fprintf('\n10. Экспорт результатов...\n');

% Создаем структуру с результатами
results.dt = dt;
results.T = T;
results.N = N;
results.true_state = true_state;
results.measurements = measurements;
results.estimated_state = x_est_history;
results.covariance = P_est_history;
results.kalman_gain = K_history;
results.innovations = innovation_history;
results.errors.position = error_position;
results.errors.velocity = error_velocity;
results.statistics.RMSE_position = RMSE_position;
results.statistics.RMSE_velocity = RMSE_velocity;

% Сохраняем в файл
save('kalman_results.mat', 'results');
fprintf('  Результаты сохранены в kalman_results.mat\n');

% Создаем таблицу с основными результатами
summary_table = table(...
    [RMSE_position; RMSE_velocity], ...
    [MAE_position; MAE_velocity], ...
    [max(abs(error_position)); max(abs(error_velocity))], ...
    'RowNames', {'Положение', 'Скорость'}, ...
    'VariableNames', {'RMSE', 'MAE', 'MaxError'});

fprintf('\nИтоговая таблица ошибок:\n');
disp(summary_table);
